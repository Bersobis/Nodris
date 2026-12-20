//! Clamped B-spline spaces: knot vectors, basis values and derivatives.

use super::SplineError;
use crate::math::Real;

/// A univariate B-spline space: degree, basis count and open knot vector.
///
/// `knots` holds `n + degree + 1` entries, with the first and last repeated
/// `degree + 1` times, and the parameter domain is
/// `[knots[degree], knots[n]]`. Indices are zero-based throughout.
#[derive(Clone, Debug, PartialEq)]
pub struct BSplineSpace {
    degree: usize,
    n: usize,
    knots: Vec<Real>,
}

impl BSplineSpace {
    /// Clamped open-uniform space on `[0, 1]` with `n` basis functions.
    ///
    /// # Panics
    ///
    /// Panics when `n <= degree`, because such a space has no basis function
    /// with a non-empty support.
    pub fn open_uniform(degree: usize, n: usize) -> Self {
        assert!(
            n > degree,
            "a B-spline space needs at least p + 1 basis functions"
        );
        let mut knots = Vec::with_capacity(n + degree + 1);
        knots.extend(std::iter::repeat_n(0.0, degree + 1));
        let spans = (n - degree) as Real;
        for interior in 1..(n - degree) {
            knots.push(interior as Real / spans);
        }
        knots.extend(std::iter::repeat_n(1.0, degree + 1));
        Self { degree, n, knots }
    }

    /// Builds a space from an explicit clamped knot vector.
    ///
    /// The basis count follows from the length, `n = knots.len() - degree - 1`.
    /// Rejects non-finite or decreasing knots, unclamped ends, zero-width
    /// domains, and knot multiplicities greater than `degree + 1` (which would
    /// create identically zero basis functions).
    pub fn from_knots(degree: usize, knots: Vec<Real>) -> Result<Self, SplineError> {
        let min_len = degree.checked_add(1).and_then(|k| k.checked_mul(2));
        if min_len.is_none_or(|min| knots.len() < min) {
            return Err(SplineError::KnotCount {
                knots: knots.len(),
                degree,
            });
        }
        if knots.iter().any(|knot| !knot.is_finite())
            || knots.windows(2).any(|pair| pair[1] < pair[0])
        {
            return Err(SplineError::KnotsNotIncreasing);
        }
        let last = knots.len() - 1;
        let clamped = knots[..=degree].iter().all(|&knot| knot == knots[0])
            && knots[last - degree..]
                .iter()
                .all(|&knot| knot == knots[last]);
        if !clamped {
            return Err(SplineError::KnotsNotClamped);
        }
        let n = knots.len() - degree - 1;
        if knots[n] <= knots[degree] {
            return Err(SplineError::DegenerateDomain);
        }
        if knots[degree + 1] <= knots[degree] || knots[n] <= knots[n - 1] {
            return Err(SplineError::ExcessKnotMultiplicity);
        }
        let mut run = 0;
        let mut previous = None;
        for &knot in &knots[degree + 1..n] {
            run = if Some(knot) == previous { run + 1 } else { 1 };
            previous = Some(knot);
            if run > degree + 1 {
                return Err(SplineError::ExcessKnotMultiplicity);
            }
        }
        Ok(Self { degree, n, knots })
    }

    /// Degree implied by a knot vector and a basis count.
    ///
    /// Returns `None` when the two are incompatible, which is the check a patch
    /// makes before it builds either direction.
    pub fn degree_for(knots: &[Real], basis_count: usize) -> Option<usize> {
        basis_count
            .checked_add(1)
            .and_then(|needed| knots.len().checked_sub(needed))
    }

    /// Non-empty knot spans, as `[start, end]` pairs.
    ///
    /// Integration over a spline space runs span by span: a single rule across
    /// an interior knot would integrate a `C0` function as if it were smooth.
    pub fn knot_spans(&self) -> Vec<(Real, Real)> {
        let mut spans = Vec::new();
        let mut start = self.knots[self.degree];
        for &end in &self.knots[self.degree + 1..=self.n] {
            if end > start {
                spans.push((start, end));
                start = end;
            }
        }
        spans
    }

    /// Polynomial degree.
    pub fn degree(&self) -> usize {
        self.degree
    }

    /// Number of basis functions.
    pub fn n(&self) -> usize {
        self.n
    }

    /// The knot vector.
    pub fn knots(&self) -> &[Real] {
        &self.knots
    }

    /// Parametric domain, as a closed interval.
    pub fn domain(&self) -> (Real, Real) {
        (self.knots[self.degree], self.knots[self.n])
    }

    /// Exact multiplicity of `u` in the knot vector (`0` for `NaN`).
    pub fn knot_multiplicity(&self, u: Real) -> usize {
        self.knots.iter().filter(|&&knot| knot == u).count()
    }

    /// Greville abscissae for exact linear coordinate reproduction.
    ///
    /// Returns `ξ_i = (1 / p) Σ_{j=1..=p} t_{i+j}` for `p >= 1`, or the knot
    /// span midpoint for `p == 0`, so `Σ_i ξ_i N_{i,p}(u) = u` over the domain.
    pub fn greville_abscissae(&self) -> Vec<Real> {
        if self.degree == 0 {
            return (0..self.n)
                .map(|i| 0.5 * (self.knots[i] + self.knots[i + 1]))
                .collect();
        }
        let p = self.degree;
        let denom = p as Real;
        (0..self.n)
            .map(|i| self.knots[i + 1..=i + p].iter().sum::<Real>() / denom)
            .collect()
    }

    /// Non-empty knot span index containing `u` (Piegl & Tiller, Algorithm A2.1).
    ///
    /// Returns `Some(span)` with `degree <= span < n` and
    /// `knots[span] < knots[span + 1]`. At the right clamp `knots[n]`, returns
    /// `n - 1` so the final non-empty span is closed. Returns `None` outside
    /// the domain or when `u` is `NaN`.
    pub fn find_span(&self, u: Real) -> Option<usize> {
        let (first, last) = self.domain();
        if !(u >= first && u <= last) {
            return None;
        }
        let mut low = self.degree;
        let mut high = self.n;
        if u == last {
            return Some(high - 1);
        }
        let mut mid = low + (high - low) / 2;
        while u < self.knots[mid] || u >= self.knots[mid + 1] {
            if u < self.knots[mid] {
                high = mid;
            } else {
                low = mid;
            }
            mid = low + (high - low) / 2;
        }
        Some(mid)
    }

    /// Active basis values on the knot span containing `u`.
    ///
    /// Returns `Some((first, values))`, where `first = span - degree` and
    /// `values[offset]` is `N_{first + offset, p}(u)` for `0..=degree`. Returns
    /// `None` outside the domain or for `NaN`.
    pub fn active_basis(&self, u: Real) -> Option<(usize, Vec<Real>)> {
        let span = self.find_span(u)?;
        Some((span - self.degree, self.eval_basis_funs(span, u)))
    }

    /// Active basis values and derivatives up to order `max_order` at `u`.
    ///
    /// Returns `Some((first, ders))`, where `first = span - degree` and
    /// `ders[k][offset]` is the `k`-th derivative of `N_{first + offset, p}`
    /// at `u`. At repeated interior knots this evaluates the right-hand
    /// derivative; at the right clamp it evaluates the left-hand derivative.
    /// Returns `None` outside the domain or for `NaN`.
    pub fn active_basis_derivatives(
        &self,
        u: Real,
        max_order: usize,
    ) -> Option<(usize, Vec<Vec<Real>>)> {
        let span = self.find_span(u)?;
        Some((span - self.degree, self.ders_basis_funs(span, u, max_order)))
    }

    /// Value of the `index`-th basis function at `u`.
    ///
    /// Returns `0.0` outside the domain (or when `index >= n`), and propagates
    /// `NaN` when `u` is `NaN`. At the clamped ends the closed-domain
    /// convention applies: the first basis is one at the left end and the last
    /// basis is one at the right end.
    pub fn basis(&self, index: usize, u: Real) -> Real {
        if u.is_nan() {
            return Real::NAN;
        }
        if index >= self.n {
            return 0.0;
        }
        let Some(span) = self.find_span(u) else {
            return 0.0;
        };
        let first = span - self.degree;
        if index < first || index > span {
            return 0.0;
        }
        self.eval_basis_funs(span, u)[index - first]
    }

    /// First derivative of the `index`-th basis function at `u`.
    ///
    /// Evaluates the analytic derivative via Piegl & Tiller Algorithm A2.3.
    /// Returns the right-hand derivative at interior knots, the left-hand
    /// derivative at the right clamp, `0.0` outside the domain (or for
    /// `degree == 0` / `index >= n`), and propagates `NaN` when `u` is `NaN`.
    pub fn basis_derivative(&self, index: usize, u: Real) -> Real {
        if u.is_nan() {
            return Real::NAN;
        }
        if self.degree == 0 || index >= self.n {
            return 0.0;
        }
        let Some(span) = self.find_span(u) else {
            return 0.0;
        };
        let first = span - self.degree;
        if index < first || index > span {
            return 0.0;
        }
        self.ders_basis_funs(span, u, 1)[1][index - first]
    }

    /// Non-zero basis functions on `span` (Piegl & Tiller, Algorithm A2.2).
    fn eval_basis_funs(&self, span: usize, u: Real) -> Vec<Real> {
        let p = self.degree;
        let mut values = vec![0.0; p + 1];
        let mut left = vec![0.0; p + 1];
        let mut right = vec![0.0; p + 1];
        values[0] = 1.0;
        for j in 1..=p {
            left[j] = u - self.knots[span + 1 - j];
            right[j] = self.knots[span + j] - u;
            let mut saved = 0.0;
            for r in 0..j {
                let denom = right[r + 1] + left[j - r];
                let temp = values[r] / denom;
                values[r] = saved + right[r + 1] * temp;
                saved = left[j - r] * temp;
            }
            values[j] = saved;
        }
        values
    }

    /// Non-zero basis functions and derivatives up to `n_ders` on `span`
    /// (Piegl & Tiller, Algorithm A2.3).
    fn ders_basis_funs(&self, span: usize, u: Real, n_ders: usize) -> Vec<Vec<Real>> {
        let p = self.degree;
        let mut ders = vec![vec![0.0; p + 1]; n_ders + 1];
        let mut ndu = vec![vec![0.0; p + 1]; p + 1];
        let mut left = vec![0.0; p + 1];
        let mut right = vec![0.0; p + 1];

        ndu[0][0] = 1.0;
        for j in 1..=p {
            left[j] = u - self.knots[span + 1 - j];
            right[j] = self.knots[span + j] - u;
            let mut saved = 0.0;
            for r in 0..j {
                // Lower triangle caches knot differences; upper caches basis values.
                ndu[j][r] = right[r + 1] + left[j - r];
                let temp = ndu[r][j - 1] / ndu[j][r];
                ndu[r][j] = saved + right[r + 1] * temp;
                saved = left[j - r] * temp;
            }
            ndu[j][j] = saved;
        }

        for j in 0..=p {
            ders[0][j] = ndu[j][p];
        }
        if n_ders == 0 || p == 0 {
            return ders;
        }

        let mut a = vec![vec![0.0; p + 1]; 2];
        let max_k = n_ders.min(p);
        for r in 0..=p {
            let mut s1 = 0;
            let mut s2 = 1;
            a[0][0] = 1.0;
            for k in 1..=max_k {
                let mut d = 0.0;
                let pk = p - k;
                if r >= k {
                    let col = r - k;
                    a[s2][0] = a[s1][0] / ndu[pk + 1][col];
                    d = a[s2][0] * ndu[col][pk];
                }
                let j1 = if r + 1 >= k { 1 } else { k - r };
                let j2 = if r <= pk + 1 { k - 1 } else { p - r };
                for j in j1..=j2 {
                    let col = r + j - k;
                    a[s2][j] = (a[s1][j] - a[s1][j - 1]) / ndu[pk + 1][col];
                    d += a[s2][j] * ndu[col][pk];
                }
                if r <= pk {
                    a[s2][k] = -a[s1][k - 1] / ndu[pk + 1][r];
                    d += a[s2][k] * ndu[r][pk];
                }
                ders[k][r] = d;
                std::mem::swap(&mut s1, &mut s2);
            }
        }

        let mut factor = p as Real;
        for (k, row) in ders.iter_mut().enumerate().take(max_k + 1).skip(1) {
            for value in row.iter_mut() {
                *value *= factor;
            }
            factor *= (p - k) as Real;
        }

        ders
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn from_knots_rebuilds_the_open_uniform_space() {
        for degree in 1..=3 {
            for n in (degree + 1)..=(degree + 4) {
                let uniform = BSplineSpace::open_uniform(degree, n);
                let rebuilt = BSplineSpace::from_knots(degree, uniform.knots().to_vec()).unwrap();
                assert_eq!(rebuilt, uniform);
                assert_eq!(rebuilt.domain(), uniform.domain());
            }
        }
    }

    #[test]
    fn from_knots_rejects_bad_vectors() {
        assert_eq!(
            BSplineSpace::from_knots(2, vec![0.0, 0.0, 1.0, 1.0]),
            Err(SplineError::KnotCount {
                knots: 4,
                degree: 2,
            })
        );
        assert_eq!(
            BSplineSpace::from_knots(1, vec![0.0, 0.0, 0.5, 0.4, 1.0, 1.0]),
            Err(SplineError::KnotsNotIncreasing)
        );
        assert_eq!(
            BSplineSpace::from_knots(1, vec![0.0, 0.1, 0.5, 1.0]),
            Err(SplineError::KnotsNotClamped)
        );
        assert_eq!(
            BSplineSpace::from_knots(1, vec![0.0, 0.0, 0.5, Real::NAN, 1.0, 1.0]),
            Err(SplineError::KnotsNotIncreasing)
        );
        assert_eq!(
            BSplineSpace::from_knots(1, vec![0.0, 0.0, 0.0, 0.0]),
            Err(SplineError::DegenerateDomain)
        );
        assert_eq!(
            BSplineSpace::from_knots(1, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
            Err(SplineError::ExcessKnotMultiplicity)
        );
        assert_eq!(
            BSplineSpace::from_knots(1, vec![0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0]),
            Err(SplineError::ExcessKnotMultiplicity)
        );
        assert_eq!(
            BSplineSpace::from_knots(0, vec![0.0, 0.0, 1.0]),
            Err(SplineError::ExcessKnotMultiplicity)
        );
    }

    #[test]
    fn degree_for_inverts_the_knot_count() {
        let knots = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
        assert_eq!(BSplineSpace::degree_for(&knots, 4), Some(2));
        assert_eq!(BSplineSpace::degree_for(&knots, 7), None);
        assert_eq!(BSplineSpace::degree_for(&knots, usize::MAX), None);
    }

    #[test]
    fn a_quadratic_basis_matches_the_closed_form() {
        let space = BSplineSpace::open_uniform(2, 3);
        assert_eq!(space.domain(), (0.0, 1.0));
        for &u in &[0.0, 0.25, 0.5, 0.75, 1.0] {
            let expected = [(1.0 - u) * (1.0 - u), 2.0 * u * (1.0 - u), u * u];
            for (index, &value) in expected.iter().enumerate() {
                let actual = space.basis(index, u);
                assert!(
                    (actual - value).abs() < 1.0e-12,
                    "N_{index}({u}) = {actual}, expected {value}"
                );
            }
        }
    }

    #[test]
    fn the_basis_partitions_to_one() {
        for degree in 0..=3 {
            for n in (degree + 1)..=(degree + 5) {
                let space = BSplineSpace::open_uniform(degree, n);
                for step in 0..=20 {
                    let u = step as Real / 20.0;
                    let sum: Real = (0..n).map(|index| space.basis(index, u)).sum();
                    assert!(
                        (sum - 1.0).abs() < 1.0e-12,
                        "degree {degree}, n {n}: basis sum {sum} at u = {u}"
                    );
                }
            }
        }
    }

    #[test]
    fn the_derivatives_sum_to_zero() {
        for degree in 1..=3 {
            for n in (degree + 1)..=(degree + 5) {
                let space = BSplineSpace::open_uniform(degree, n);
                for step in 0..=20 {
                    let u = step as Real / 20.0;
                    let sum: Real = (0..n).map(|index| space.basis_derivative(index, u)).sum();
                    assert!(
                        sum.abs() < 1.0e-10,
                        "degree {degree}, n {n}: derivative sum {sum} at u = {u}"
                    );
                }
            }
        }
    }

    #[test]
    fn the_derivative_closes_the_right_clamp() {
        let space = BSplineSpace::open_uniform(3, 6);
        let step = 1.0e-7;
        for index in 0..space.n() {
            let backward = (space.basis(index, 1.0) - space.basis(index, 1.0 - step)) / step;
            let derivative = space.basis_derivative(index, 1.0);
            assert!(
                (derivative - backward).abs() < 1.0e-5,
                "N'_{index}(1) = {derivative}, backward difference {backward}"
            );
        }
    }

    #[test]
    fn a_derivative_matches_a_finite_difference() {
        let space = BSplineSpace::open_uniform(3, 6);
        let u = 0.37;
        let step = 1.0e-6;
        for index in 0..space.n() {
            let difference =
                (space.basis(index, u + step) - space.basis(index, u - step)) / (2.0 * step);
            let derivative = space.basis_derivative(index, u);
            assert!(
                (derivative - difference).abs() < 1.0e-7,
                "N'_{index}({u}) = {derivative}, finite difference {difference}"
            );
        }
    }

    #[test]
    fn non_uniform_shifted_and_tiny_domains_hold_invariants() {
        let tiny = BSplineSpace::from_knots(1, vec![0.0, 0.0, 1.0e-13, 1.0e-13]).unwrap();
        assert_eq!(tiny.knot_spans(), vec![(0.0, 1.0e-13)]);
        let mid = 0.5e-13;
        assert!((tiny.basis(0, mid) + tiny.basis(1, mid) - 1.0).abs() < 1.0e-12);
        let dsum = tiny.basis_derivative(0, mid) + tiny.basis_derivative(1, mid);
        assert!((dsum / 1.0e13).abs() < 1.0e-10);

        let narrow_end =
            BSplineSpace::from_knots(1, vec![0.0, 0.0, 1.0 - 2.0e-13, 1.0, 1.0]).unwrap();
        let u = 1.0 - 6.0e-13;
        assert_eq!(narrow_end.find_span(u), Some(1));
        assert_eq!(narrow_end.basis(2, u), 0.0);
        let sum: Real = (0..narrow_end.n()).map(|i| narrow_end.basis(i, u)).sum();
        assert!((sum - 1.0).abs() < 1.0e-12);
    }

    #[test]
    fn out_of_domain_returns_zero_and_nan_propagates() {
        let space = BSplineSpace::open_uniform(2, 4);
        assert_eq!(space.find_span(-0.1), None);
        assert_eq!(space.find_span(1.1), None);
        assert_eq!(space.find_span(Real::NAN), None);
        assert_eq!(space.basis(0, -0.1), 0.0);
        assert_eq!(space.basis(3, 1.1), 0.0);
        assert_eq!(space.basis_derivative(0, -0.1), 0.0);
        assert!(space.basis(0, Real::NAN).is_nan());
        assert!(space.basis_derivative(0, Real::NAN).is_nan());
    }

    #[test]
    fn interior_c0_and_c_minus_1_multiplicities() {
        let c0 =
            BSplineSpace::from_knots(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
        assert_eq!(c0.knot_multiplicity(0.5), 2);
        assert_eq!(c0.knot_multiplicity(Real::NAN), 0);
        assert!((c0.basis(2, 0.5) - 1.0).abs() < 1.0e-12);
        let step = 1.0e-7;
        for index in 0..c0.n() {
            let forward = (c0.basis(index, 0.5 + step) - c0.basis(index, 0.5)) / step;
            let derivative = c0.basis_derivative(index, 0.5);
            assert!(
                (derivative - forward).abs() < 1.0e-5,
                "N'_{index}(0.5+) = {derivative}, forward difference {forward}"
            );
        }

        let broken = BSplineSpace::from_knots(1, vec![0.0, 0.0, 0.5, 0.5, 1.0, 1.0]).unwrap();
        assert_eq!(broken.knot_multiplicity(0.5), 2);
        assert_eq!(broken.find_span(0.5), Some(3));
        assert!((broken.basis(2, 0.5) - 1.0).abs() < 1.0e-12);
    }

    #[test]
    fn second_derivatives_match_finite_difference() {
        let space = BSplineSpace::open_uniform(3, 6);
        let step = 1.0e-6;
        for &u in &[0.2, 0.42, 0.78] {
            let (first, ders) = space.active_basis_derivatives(u, 2).unwrap();
            let d2_sum: Real = ders[2].iter().sum();
            assert!(d2_sum.abs() < 1.0e-9, "second derivative sum {d2_sum}");
            for (offset, &d2) in ders[2].iter().enumerate() {
                let index = first + offset;
                let fd = (space.basis_derivative(index, u + step)
                    - space.basis_derivative(index, u - step))
                    / (2.0 * step);
                assert!(
                    (d2 - fd).abs() < 1.0e-6,
                    "N''_{index}({u}) = {d2}, finite difference {fd}"
                );
            }
        }
    }

    #[test]
    fn greville_abscissae_reproduce_linear_functions() {
        for degree in 1..=4 {
            let mut knots = vec![2.0; degree + 1];
            knots.extend([2.75, 3.2, 4.7]);
            knots.extend(std::iter::repeat_n(5.0, degree + 1));
            let space = BSplineSpace::from_knots(degree, knots).unwrap();
            let xi = space.greville_abscissae();
            for step in 0..=20 {
                let u = 2.0 + 3.0 * (step as Real / 20.0);
                let x: Real = xi
                    .iter()
                    .enumerate()
                    .map(|(i, &g)| g * space.basis(i, u))
                    .sum();
                let dx: Real = xi
                    .iter()
                    .enumerate()
                    .map(|(i, &g)| g * space.basis_derivative(i, u))
                    .sum();
                assert!((x - u).abs() < 1.0e-12, "p={degree}: {x} vs {u}");
                assert!((dx - 1.0).abs() < 1.0e-10, "p={degree}: dx={dx}");
            }
        }
    }

    #[test]
    fn degree_zero_basis_and_spans() {
        let space = BSplineSpace::from_knots(0, vec![0.0, 0.4, 1.0]).unwrap();
        assert_eq!(space.knot_spans(), vec![(0.0, 0.4), (0.4, 1.0)]);
        assert_eq!(space.basis(0, 0.0), 1.0);
        assert_eq!(space.basis(1, 0.4), 1.0);
        assert_eq!(space.basis(1, 1.0), 1.0);
        assert_eq!(space.basis_derivative(0, 0.2), 0.0);
        assert_eq!(space.greville_abscissae(), vec![0.2, 0.7]);
    }
}
