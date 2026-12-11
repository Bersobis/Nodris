//! Sparse symmetric storage with a direct factorisation.
//!
//! A stiffness matrix couples an equation only to the equations its elements
//! share. A band stores every slot between the first and last coupled
//! equation in a row, so a wide band wastes space on zeros. This module stores
//! the coupled entries only, by row, and factors them in an order chosen to
//! keep the factor entries few.
//!
//! [`SparseMatrix`] is the assembly form. Entries are added by global column,
//! so an assembly loop can write either triangle. [`SparseMatrix::factor`]
//! reads the lower triangle, reorders it by minimum degree, and returns a
//! factor that solves against many right-hand sides.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use super::error::SolveError;
use super::index::OldIndex;
use super::tolerance::{PIVOT_RELATIVE, RESIDUAL};
use super::Real;

/// Symmetric matrix stored as sorted lower-triangle rows.
///
/// Row `i` holds the columns `j <= i` that carry a value, in ascending order.
/// Callers add each symmetric pair once, as with
/// [`BandedMatrix`](super::linalg::BandedMatrix). A repeated add to the same
/// entry accumulates, and an explicit zero stays stored, so `stored` counts
/// pairs the caller wrote.
#[derive(Clone, Debug, Default)]
pub struct SparseMatrix {
    n: usize,
    rows: Vec<Vec<(usize, Real)>>,
}

impl SparseMatrix {
    /// Zero matrix of dimension `n`, with no stored entries.
    pub fn new(n: usize) -> Self {
        Self {
            n,
            rows: vec![Vec::new(); n],
        }
    }

    /// Matrix dimension.
    #[inline]
    pub fn dim(&self) -> usize {
        self.n
    }

    /// Stored lower-triangle entries, explicit zeros included.
    #[inline]
    pub fn stored(&self) -> usize {
        self.rows.iter().map(Vec::len).sum()
    }

    /// Adds `v` to `(i, j)` and `(j, i)` by writing the lower slot once.
    ///
    /// # Panics
    /// Panics when an index is out of range or `v` is not finite. A dropped
    /// stiffness contribution would solve cleanly to a wrong answer, so the
    /// write is refused rather than ignored.
    pub fn add_symmetric(&mut self, i: usize, j: usize, v: Real) {
        assert!(i < self.n && j < self.n, "sparse index out of range");
        assert!(v.is_finite(), "stiffness contribution must be finite");
        let (hi, lo) = if i >= j { (i, j) } else { (j, i) };
        let row = &mut self.rows[hi];
        match row.binary_search_by_key(&lo, |&(column, _)| column) {
            Ok(position) => row[position].1 += v,
            Err(position) => row.insert(position, (lo, v)),
        }
    }

    /// Reads `A(i, j)`, returning zero for an entry that was never written.
    ///
    /// # Panics
    /// Panics when an index is out of range.
    pub fn get(&self, i: usize, j: usize) -> Real {
        assert!(i < self.n && j < self.n, "sparse index out of range");
        let (hi, lo) = if i >= j { (i, j) } else { (j, i) };
        let row = &self.rows[hi];
        match row.binary_search_by_key(&lo, |&(column, _)| column) {
            Ok(position) => row[position].1,
            Err(_) => 0.0,
        }
    }

    /// Lower-triangle row `i` as `(column, value)` pairs.
    pub fn row(&self, i: usize) -> &[(usize, Real)] {
        assert!(i < self.n, "sparse index out of range");
        &self.rows[i]
    }

    /// Matrix-vector product `self * rhs`.
    ///
    /// # Panics
    /// Panics when `rhs` has a different length from the matrix.
    pub fn mul_vec(&self, rhs: &[Real]) -> Vec<Real> {
        assert_eq!(rhs.len(), self.n, "rhs length must match matrix size");
        let mut out = vec![0.0; self.n];
        for (i, row) in self.rows.iter().enumerate() {
            for &(j, value) in row {
                out[i] += value * rhs[j];
                if j != i {
                    out[j] += value * rhs[i];
                }
            }
        }
        out
    }

    fn residual_report(&self, x: &[Real], b: &[Real]) -> (usize, Real) {
        assert_eq!(x.len(), self.n, "solution length must match matrix size");
        assert_eq!(b.len(), self.n, "rhs length must match matrix size");
        let y = self.mul_vec(x);
        let (equation, worst) = y
            .iter()
            .zip(b)
            .enumerate()
            .map(|(i, (&yi, &bi))| (i, (yi - bi).abs()))
            .fold(
                (0, 0.0),
                |best, current| {
                    if current.1 > best.1 {
                        current
                    } else {
                        best
                    }
                },
            );
        let scale = b
            .iter()
            .fold(0.0 as Real, |largest, &value| largest.max(value.abs()));
        let value = if scale > 0.0 { worst / scale } else { worst };
        (equation, value)
    }

    /// Factors the matrix and returns the owning factor.
    ///
    /// The matrix is consumed: on success the result holds both the factor and
    /// an unfactored copy for the residual check, so a stale factor cannot be
    /// reused after the stiffness changes. On error everything is dropped.
    ///
    /// The factorisation is unpivoted, which needs a positive definite matrix.
    /// The pivot test is relative to each equation's original diagonal, so the
    /// verdict does not depend on the units of the stiffness matrix. A pivot
    /// that is negative, non-finite or too small returns the same typed
    /// [`SolveError`] as the banded path, with the equation in the original
    /// numbering.
    pub fn factor(self) -> Result<SparseLdlt, SolveError> {
        let n = self.n;
        let (permutation, pattern) = order_and_pattern(&self);
        let inverse = invert(&permutation);
        let original_diagonal: Vec<Real> = (0..n).map(|i| self.get(i, i)).collect();

        // Rows of `A` in the new numbering, lower triangle only.
        let mut lower: Vec<Vec<(usize, Real)>> = vec![Vec::new(); n];
        for old_row in 0..n {
            let new_row = inverse[old_row];
            for &(old_column, value) in &self.rows[old_row] {
                let new_column = inverse[old_column];
                // The renumbering can turn a stored pair over, so each pair
                // goes to the lower of its two new positions.
                if new_column <= new_row {
                    lower[new_row].push((new_column, value));
                } else {
                    lower[new_column].push((new_row, value));
                }
            }
        }
        for row in lower.iter_mut() {
            row.sort_by_key(|&(column, _)| column);
        }

        // Numeric factorisation over the pattern from the ordering. The
        // pattern of row `p` lists every column `q < p` that can be nonzero,
        // and row `p` of `L` has `L(p, q) = (A(p, q) - sum_{r<q} L(p, r)
        // L(q, r) D[r]) / D[q]` over the shared earlier columns.
        let mut rows: Vec<Vec<(usize, Real)>> = vec![Vec::new(); n];
        let mut diagonal = vec![0.0; n];
        let mut stored = 0usize;
        for p in 0..n {
            let columns = &pattern[p];
            debug_assert!(
                columns.iter().all(|&q| q < p),
                "pattern row {p}: {columns:?}"
            );
            let mut factor_row: Vec<(usize, Real)> = Vec::with_capacity(columns.len());
            let mut next = 0usize;
            for &q in columns {
                while next < lower[p].len() && lower[p][next].0 < q {
                    next += 1;
                }
                let mut t = match lower[p].get(next) {
                    Some(&(column, value)) if column == q => value,
                    _ => 0.0,
                };
                let mut k = 0usize;
                for &(r, l) in &factor_row {
                    while k < rows[q].len() && rows[q][k].0 < r {
                        k += 1;
                    }
                    if let Some(&(column, value)) = rows[q].get(k) {
                        if column == r {
                            t -= l * value * diagonal[r];
                        }
                    }
                }
                factor_row.push((q, t / diagonal[q]));
            }

            let mut pivot_value = match lower[p].last() {
                Some(&(column, value)) if column == p => value,
                _ => 0.0,
            };
            for &(r, l) in &factor_row {
                pivot_value -= l * l * diagonal[r];
            }
            let old_equation = permutation[p].get();
            if !pivot_value.is_finite() {
                return Err(SolveError::NotFinite {
                    equation: old_equation,
                });
            }
            if pivot_value < 0.0 {
                return Err(SolveError::NotPositiveDefinite {
                    equation: old_equation,
                });
            }
            if pivot_value <= PIVOT_RELATIVE * original_diagonal[old_equation] {
                return Err(SolveError::Singular {
                    equation: old_equation,
                });
            }
            diagonal[p] = pivot_value;
            stored += factor_row.len();
            rows[p] = factor_row;
        }

        Ok(SparseLdlt {
            a: self,
            permutation,
            rows,
            diagonal,
            stored,
        })
    }
}

/// A factorised [`SparseMatrix`] in a minimum-degree numbering.
///
/// `permutation[new] = old`, in the same direction as
/// [`Permutation`](super::index::Permutation). The factor holds the entries of
/// `L`, one row per new equation, with the pivot `D` beside them. `stored`
/// counts the factor entries, which is the number the banded path is compared
/// against.
#[derive(Clone, Debug)]
pub struct SparseLdlt {
    a: SparseMatrix,
    permutation: Vec<OldIndex>,
    rows: Vec<Vec<(usize, Real)>>,
    diagonal: Vec<Real>,
    stored: usize,
}

impl SparseLdlt {
    /// Factor entries stored, excluding the diagonal. Compare with
    /// [`BandedMatrix::stored`](super::linalg::BandedMatrix::stored), which
    /// counts band slots including zeros.
    pub fn stored(&self) -> usize {
        self.stored
    }

    /// Solves `A x = b`, overwriting `b` with the solution.
    ///
    /// The right-hand side is checked for finite values before substitution,
    /// and the relative residual is checked afterwards. Both failures are
    /// typed [`SolveError`]s in the original numbering, so a bad load cannot
    /// put NaN into a result.
    ///
    /// # Panics
    /// Panics when `b` has a different length from the matrix.
    pub fn solve(&self, b: &mut [Real]) -> Result<(), SolveError> {
        let n = self.a.n;
        assert_eq!(b.len(), n, "rhs length must match matrix size");
        for (equation, &value) in b.iter().enumerate() {
            if !value.is_finite() {
                return Err(SolveError::NonFiniteRightHandSide { equation });
            }
        }
        let rhs = b.to_vec();

        // Permute, forward-substitute, scale, back-substitute, unpermute.
        let mut x: Vec<Real> = (0..n).map(|new| b[self.permutation[new].get()]).collect();
        for p in 0..n {
            let mut s = x[p];
            for &(column, value) in &self.rows[p] {
                s -= value * x[column];
            }
            x[p] = s;
        }
        for p in 0..n {
            x[p] /= self.diagonal[p];
        }
        for q in (0..n).rev() {
            let xq = x[q];
            for &(column, value) in &self.rows[q] {
                x[column] -= value * xq;
            }
        }
        for new in 0..n {
            b[self.permutation[new].get()] = x[new];
        }

        let (equation, residual) = self.a.residual_report(b, &rhs);
        if !residual.is_finite() || residual > RESIDUAL {
            return Err(SolveError::ResidualTooLarge { equation, residual });
        }
        Ok(())
    }
}

/// Minimum-degree elimination order of the graph of `matrix`.
///
/// Ties go to the lowest original number, so the order is a function of the
/// matrix and not of the run. A disconnected graph is ordered part by part.
/// Explicit zero entries count as graph edges: dropping one can only reduce
/// fill, and the caller decides what was written.
pub fn minimum_degree_order(matrix: &SparseMatrix) -> Vec<OldIndex> {
    order_and_pattern(matrix).0
}

/// The minimum-degree order and the row pattern of its factor.
///
/// `pattern[p]` lists the columns `q < p` that row `p` of `L` can hold, in
/// ascending order. Eliminating a node joins its remaining neighbours, so
/// those pairs are the fill: the ordering pass is the only place that has to
/// follow the graph.
fn order_and_pattern(matrix: &SparseMatrix) -> (Vec<OldIndex>, Vec<Vec<usize>>) {
    let n = matrix.n;
    let mut graph: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (i, row) in matrix.rows.iter().enumerate() {
        for &(j, _) in row {
            if j != i {
                graph[i].push(j);
                graph[j].push(i);
            }
        }
    }
    for neighbours in graph.iter_mut() {
        neighbours.sort_unstable();
        neighbours.dedup();
    }

    let mut active = vec![true; n];
    let mut heap: BinaryHeap<(Reverse<usize>, Reverse<usize>)> = graph
        .iter()
        .enumerate()
        .map(|(node, neighbours)| (Reverse(neighbours.len()), Reverse(node)))
        .collect();
    let mut order: Vec<OldIndex> = Vec::with_capacity(n);
    let mut edges: Vec<(usize, usize)> = Vec::new();
    while let Some((Reverse(degree), Reverse(node))) = heap.pop() {
        if !active[node] || degree != graph[node].len() {
            continue;
        }
        active[node] = false;
        let column = order.len();
        order.push(OldIndex::new(node));
        let neighbours = std::mem::take(&mut graph[node]);
        for &neighbour in &neighbours {
            graph[neighbour].retain(|&value| value != node);
            edges.push((column, neighbour));
        }
        for (index, &a) in neighbours.iter().enumerate() {
            for &b in &neighbours[index + 1..] {
                if let Err(at) = graph[a].binary_search(&b) {
                    graph[a].insert(at, b);
                }
                if let Err(at) = graph[b].binary_search(&a) {
                    graph[b].insert(at, a);
                }
            }
        }
        for &neighbour in &neighbours {
            heap.push((Reverse(graph[neighbour].len()), Reverse(neighbour)));
        }
    }

    let inverse = invert(&order);
    let mut pattern: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (column, node) in edges {
        pattern[inverse[node]].push(column);
    }
    for row in pattern.iter_mut() {
        row.sort_unstable();
    }
    (order, pattern)
}

fn invert(permutation: &[OldIndex]) -> Vec<usize> {
    let mut inverse = vec![0usize; permutation.len()];
    for (new_index, &old) in permutation.iter().enumerate() {
        inverse[old.get()] = new_index;
    }
    inverse
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::linalg::BandedMatrix;

    fn seeded_spd_sparse(n: usize, half_width: usize) -> SparseMatrix {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = move || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 11) as f64) / ((1u64 << 53) as f64)
        };
        let mut matrix = SparseMatrix::new(n);
        for i in 0..n {
            matrix.add_symmetric(i, i, 2.0 + next());
            for j in (i + 1)..(i + half_width).min(n) {
                matrix.add_symmetric(i, j, next() - 0.25);
            }
        }
        matrix
    }

    fn diagonal(n: usize) -> SparseMatrix {
        let mut matrix = SparseMatrix::new(n);
        for i in 0..n {
            matrix.add_symmetric(i, i, 1.0);
        }
        matrix
    }

    #[test]
    fn sparse_solve_matches_the_banded_solve_on_a_seeded_system() {
        let n = 12;
        let sparse = seeded_spd_sparse(n, 3);
        let mut banded = BandedMatrix::new(n, 3);
        for i in 0..n {
            for j in i.saturating_sub(2)..=i {
                banded.add_symmetric(i, j, sparse.get(i, j));
            }
        }
        let rhs: Vec<Real> = (0..n).map(|i| 1.0 + i as Real).collect();
        let mut sparse_rhs = rhs.clone();
        sparse
            .clone()
            .factor()
            .expect("the seeded sparse system factors")
            .solve(&mut sparse_rhs)
            .expect("the seeded sparse system solves");
        let mut banded_rhs = rhs;
        banded
            .factor()
            .expect("the seeded banded system factors")
            .solve(&mut banded_rhs)
            .expect("the seeded banded system solves");
        for (actual, expected) in sparse_rhs.iter().zip(&banded_rhs) {
            assert!((actual - expected).abs() <= 1e-9 * expected.abs().max(1.0));
        }
    }

    #[test]
    fn a_wide_band_stores_more_than_the_sparse_factor() {
        // A coupling between the first and last equation makes the band span
        // the whole matrix. The sparse factor keeps only the pattern and its
        // fill.
        let n = 10;
        let mut sparse = SparseMatrix::new(n);
        for i in 0..n {
            sparse.add_symmetric(i, i, 4.0);
            if i + 1 < n {
                sparse.add_symmetric(i, i + 1, -1.0);
            }
        }
        sparse.add_symmetric(0, n - 1, 0.25);
        let factor = sparse
            .clone()
            .factor()
            .expect("the corner-coupled system factors");
        assert!(factor.stored() < n * n);
        let mut rhs = vec![1.0; n];
        factor
            .solve(&mut rhs)
            .expect("the corner-coupled system solves");
        let product = sparse.mul_vec(&rhs);
        for (value, expected) in product.iter().zip(vec![1.0; n]) {
            assert!((value - expected).abs() < 1e-8);
        }
    }

    #[test]
    fn a_filled_grid_solves_to_its_residual() {
        let m = 6;
        let n = m * m;
        let mut a = SparseMatrix::new(n);
        for i in 0..m {
            for j in 0..m {
                let k = i * m + j;
                a.add_symmetric(k, k, 4.0);
                if j + 1 < m {
                    a.add_symmetric(k, k + 1, -1.0);
                }
                if i + 1 < m {
                    a.add_symmetric(k, k + m, -1.0);
                }
            }
        }
        let b: Vec<Real> = (0..n).map(|i| 1.0 + i as Real).collect();
        let mut x = b.clone();
        a.clone()
            .factor()
            .expect("the grid factors")
            .solve(&mut x)
            .expect("the grid solves");
        let product = a.mul_vec(&x);
        for (got, want) in product.iter().zip(&b) {
            assert!((got - want).abs() < 1e-8, "got {got} want {want}");
        }
    }

    #[test]
    fn singular_and_indefinite_systems_are_refused() {
        let mut singular = SparseMatrix::new(2);
        singular.add_symmetric(0, 0, 1.0);
        assert_eq!(
            singular.factor().err(),
            Some(SolveError::Singular { equation: 1 })
        );
        let mut indefinite = SparseMatrix::new(2);
        indefinite.add_symmetric(0, 0, -1.0);
        indefinite.add_symmetric(1, 1, 1.0);
        assert_eq!(
            indefinite.factor().err(),
            Some(SolveError::NotPositiveDefinite { equation: 0 })
        );
    }

    #[test]
    fn a_non_finite_load_is_refused_before_substitution() {
        let factored = diagonal(2).factor().expect("the diagonal factors");
        let mut rhs = vec![1.0, Real::NAN];
        assert_eq!(
            factored.solve(&mut rhs),
            Err(SolveError::NonFiniteRightHandSide { equation: 1 })
        );
    }
}
