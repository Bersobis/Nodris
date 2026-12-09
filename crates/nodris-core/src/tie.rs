//! Mortar rows for non-conforming patch seams.
//!
//! A seam whose two patches were refined differently cannot be joined by
//! sharing control points: the same physical curve is described twice, by two
//! different spline spaces. The coupling used here is the mortar condition in
//! its simplest, parameter-free form: the master edge's displacement trace is
//! projected onto the slave edge space in L2, and the resulting coefficient map
//! becomes a master-slave constraint.
//!
//! For a slave edge space `S` and a master edge space `M` the projection is the
//! solution of
//!
//! ```text
//!     ∫ Ns_i (Σ_k a_k Ns_k) ds = ∫ Ns_i (Σ_j b_j Nm_j) ds    for every i
//!     M a = C b,        M_ik = ∫ Ns_i Ns_k ds,   C_ij = ∫ Ns_i Nm_j ds
//! ```
//!
//! so `a = W b` with `W = M⁻¹ C`. Row `i` of `W` lists the master coefficients
//! that slave coefficient `i` follows. Three properties are the reason this is
//! the coupling of record:
//!
//! - **Exact for a representable master field.** If the master trace already
//!   lies in the slave space, `M a = C b = M b`, so `a = b`. A constant or
//!   linear field crosses the seam unchanged rather than approximately.
//! - **Partition of unity.** `M (1) = C (1)`, so every row of `W` sums to one:
//!   the constraint cannot manufacture or absorb a rigid-body motion.
//! - **No parameter.** `M` is the slave edge's mass matrix, not a tunable
//!   quantity, so nothing has to be re-tuned when the mesh or the thickness
//!   changes.
//!
//! Eliminating the slave coefficients with `W` is primal-consistent but not
//! dual-consistent under a traction load: loads mapped back with `Wᵀ` do not
//! generally equal the master edge's consistent load, because `WᵀC ≠ M_m` when
//! the two edge spaces are not nested. A constant or linear field still crosses
//! the seam, but a solve can retain a few percent of projection error. An exact
//! traction patch test needs a Lagrange-multiplier mortar system rather than
//! this elimination.
//!
//! The operator is a pure function of two patch edges. Wiring it into the tie
//! table is a separate step: a declared tie whose edges match one to one needs
//! no projection, and only a differently refined seam reaches this module.
//!
//! The claim above is stated where a reader will look for it: the primal/dual
//! limit and the coverage of non-conforming seams are written down in
//! `docs/SOLVER-GUARANTEES.md` under "Seam coupling". Nothing in this module
//! claims dual consistency, and a seam that is not conforming is refused at
//! build time rather than coupled approximately.

use crate::math::{Real, Vec3};
use crate::model::PatchEdge;
use crate::spline::BSplinePatch;

/// Why a mortar projection could not be built.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TieError {
    /// One of the edges has no basis function.
    EmptyEdge,
    /// A point of the slave edge does not lie on the master edge, so the two
    /// edges are not the same curve.
    NotTheSameCurve,
    /// The slave edge mass matrix is singular, which means the slave space is
    /// degenerate rather than merely small.
    SingularMass,
}

impl std::fmt::Display for TieError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::EmptyEdge => write!(f, "a patch edge has no basis function"),
            Self::NotTheSameCurve => write!(f, "the two edges are not the same curve"),
            Self::SingularMass => write!(f, "the slave edge mass matrix is singular"),
        }
    }
}

impl std::error::Error for TieError {}

/// Four-point Gauss–Legendre rule on `[-1, 1]`.
///
/// A product of two cubic edge bases has degree six, which this rule
/// integrates exactly; the edge spaces in this kernel are quadratic at most.
const GAUSS: [(Real, Real); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_8),
    (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_8),
];

/// How many Newton steps the edge inversion may take.
const INVERSION_STEPS: usize = 40;

/// Samples per knot span in the coarse scan that starts an edge projection.
const PROJECTION_SAMPLES: usize = 8;

/// The weights of an edge's control points at a parametric point.
///
/// The values follow the edge's own basis order, which is the order
/// [`SplinePatch::edge_nodes`] returns for the same edge, so the two can be
/// zipped into node weights.
///
/// [`SplinePatch::edge_nodes`]: crate::model::SplinePatch::edge_nodes
pub fn edge_weights(patch: &BSplinePatch, edge: PatchEdge, parameter: Real) -> Vec<Real> {
    basis_values(edge_space(patch, edge), parameter)
}

/// The distance from a slave edge to the master edge, if every sampled point of
/// the slave lies within `tolerance` of the master edge.
///
/// `None` means the slave edge leaves the master edge somewhere, so the two are
/// not the same curve and cannot be a seam. A seam that is only partly covered
/// still returns `Some`: this asks whether one edge lies on the other, not
/// whether the two edges have the same extent.
pub fn edge_lies_on(
    slave: &BSplinePatch,
    slave_edge: PatchEdge,
    master: &BSplinePatch,
    master_edge: PatchEdge,
    tolerance: Real,
) -> Option<Real> {
    let mut worst: Real = 0.0;
    for (start, end) in edge_space(slave, slave_edge).knot_spans() {
        for step in 0..=PROJECTION_SAMPLES {
            let t = start + (end - start) * step as Real / PROJECTION_SAMPLES as Real;
            let point = point_on_edge(slave, slave_edge, t);
            let parameter = project_on_edge(master, master_edge, point, tolerance)?;
            let distance = (point_on_edge(master, master_edge, parameter) - point).norm();
            worst = worst.max(distance);
        }
    }
    Some(worst)
}

/// The parameter of the edge point closest to `target`, if that point is within
/// `tolerance`.
///
/// A coarse scan over every knot span starts the search, so a member end near
/// but not on the edge is found even when Newton's method alone would wander to
/// a different part of the curve.
pub fn project_on_edge(
    patch: &BSplinePatch,
    edge: PatchEdge,
    target: Vec3,
    tolerance: Real,
) -> Option<Real> {
    let mut closest = (Real::INFINITY, 0.0);
    for (start, end) in edge_space(patch, edge).knot_spans() {
        for step in 0..=PROJECTION_SAMPLES {
            let t = start + (end - start) * step as Real / PROJECTION_SAMPLES as Real;
            let distance = (point_on_edge(patch, edge, t) - target).norm();
            if distance < closest.0 {
                closest = (distance, t);
            }
        }
    }
    invert_edge_from(patch, edge, target, closest.1, tolerance).ok()
}

/// The mortar map `W = M⁻¹ C` for one seam.
///
/// `rows[i][j]` is the weight of master edge basis function `j` in the value of
/// slave edge basis function `i`. The outer index follows the slave patch's
/// [`edge_nodes`] order, the inner one the master's, so both can be turned into
/// node ids by zipping with those lists.
///
/// `tolerance` is a distance in model units. A slave quadrature point further
/// than that from the master edge means the two edges are not the same curve.
///
/// [`edge_nodes`]: crate::model::SplinePatch::edge_nodes
pub fn mortar_rows(
    slave: &BSplinePatch,
    slave_edge: PatchEdge,
    master: &BSplinePatch,
    master_edge: PatchEdge,
    tolerance: Real,
) -> Result<Vec<Vec<Real>>, TieError> {
    let slave_space = edge_space(slave, slave_edge);
    let master_space = edge_space(master, master_edge);
    let (slave_count, master_count) = (slave_space.n(), master_space.n());
    if slave_count == 0 || master_count == 0 {
        return Err(TieError::EmptyEdge);
    }

    let mut mass = vec![vec![0.0; slave_count]; slave_count];
    let mut coupling = vec![vec![0.0; master_count]; slave_count];
    for (start, end) in slave_space.knot_spans() {
        let half = 0.5 * (end - start);
        for &(node, weight) in &GAUSS {
            let t = 0.5 * (start + end) + half * node;
            let point = point_on_edge(slave, slave_edge, t);
            let eta = invert_edge(master, master_edge, point, tolerance)?;
            let measure = edge_tangent(slave, slave_edge, t).norm() * weight * half;
            if !(measure.is_finite() && measure > 0.0) {
                return Err(TieError::NotTheSameCurve);
            }
            let slave_basis = basis_values(slave_space, t);
            let master_basis = basis_values(master_space, eta);
            for (row, &slave_value) in slave_basis.iter().enumerate() {
                for (column, &other) in slave_basis.iter().enumerate() {
                    mass[row][column] += slave_value * other * measure;
                }
                for (column, &master_value) in master_basis.iter().enumerate() {
                    coupling[row][column] += slave_value * master_value * measure;
                }
            }
        }
    }

    cholesky_solve(mass, coupling, slave_count, master_count)
}

/// Every basis function of one edge space at a parameter, in basis order.
fn basis_values(space: &crate::spline::BSplineSpace, t: Real) -> Vec<Real> {
    (0..space.n()).map(|index| space.basis(index, t)).collect()
}

/// The spline space running along one edge.
fn edge_space(patch: &BSplinePatch, edge: PatchEdge) -> &crate::spline::BSplineSpace {
    match edge {
        PatchEdge::Xi0 | PatchEdge::Xi1 => patch.space_v(),
        PatchEdge::Eta0 | PatchEdge::Eta1 => patch.space_u(),
    }
}

/// A point of one edge at its own parameter.
fn point_on_edge(patch: &BSplinePatch, edge: PatchEdge, t: Real) -> Vec3 {
    let ((u0, u1), (v0, v1)) = patch.domain();
    match edge {
        PatchEdge::Xi0 => patch.point(u0, t),
        PatchEdge::Xi1 => patch.point(u1, t),
        PatchEdge::Eta0 => patch.point(t, v0),
        PatchEdge::Eta1 => patch.point(t, v1),
    }
}

/// The tangent of one edge at its own parameter, `dx/dt`.
fn edge_tangent(patch: &BSplinePatch, edge: PatchEdge, t: Real) -> Vec3 {
    let ((u0, u1), (v0, v1)) = patch.domain();
    match edge {
        PatchEdge::Xi0 => patch.tangents(u0, t).1,
        PatchEdge::Xi1 => patch.tangents(u1, t).1,
        PatchEdge::Eta0 => patch.tangents(t, v0).0,
        PatchEdge::Eta1 => patch.tangents(t, v1).0,
    }
}

/// Finds the master parameter whose edge point is `target`.
///
/// Newton's method on `|x(η) − target|²` with the parameter clamped to the
/// domain, then a residual check: a point that is not on the curve is reported
/// rather than returned as a nearby parameter.
fn invert_edge(
    master: &BSplinePatch,
    edge: PatchEdge,
    target: Vec3,
    tolerance: Real,
) -> Result<Real, TieError> {
    let (start, end) = edge_space(master, edge).domain();
    invert_edge_from(master, edge, target, 0.5 * (start + end), tolerance)
}

/// Newton inversion from a given starting parameter.
fn invert_edge_from(
    master: &BSplinePatch,
    edge: PatchEdge,
    target: Vec3,
    start: Real,
    tolerance: Real,
) -> Result<Real, TieError> {
    let (first, last) = edge_space(master, edge).domain();
    let mut eta = start.clamp(first, last);
    for _ in 0..INVERSION_STEPS {
        let residual = point_on_edge(master, edge, eta) - target;
        if residual.norm() <= tolerance {
            return Ok(eta);
        }
        let tangent = edge_tangent(master, edge, eta);
        let slope = tangent.dot(tangent);
        if slope.is_nan() || slope <= 0.0 {
            break;
        }
        let step = residual.dot(tangent) / slope;
        let next = (eta - step).clamp(first, last);
        if (next - eta).abs() <= Real::EPSILON {
            break;
        }
        eta = next;
    }
    let residual = (point_on_edge(master, edge, eta) - target).norm();
    if residual <= tolerance {
        Ok(eta)
    } else {
        Err(TieError::NotTheSameCurve)
    }
}

/// Solves `M X = C` for the `slave_count × master_count` matrix `X`.
///
/// `M` is the slave edge mass matrix: symmetric and positive definite for a
/// valid space. Cholesky is used rather than a general elimination because a
/// non-positive pivot is exactly the degeneracy that should be reported.
fn cholesky_solve(
    mut mass: Vec<Vec<Real>>,
    right_hand_side: Vec<Vec<Real>>,
    size: usize,
    columns: usize,
) -> Result<Vec<Vec<Real>>, TieError> {
    for row in 0..size {
        for column in 0..=row {
            let mut sum = mass[row][column];
            for k in 0..column {
                sum -= mass[row][k] * mass[column][k];
            }
            if row == column {
                if sum.is_nan() || sum <= 0.0 {
                    return Err(TieError::SingularMass);
                }
                mass[row][column] = sum.sqrt();
            } else {
                mass[row][column] = sum / mass[column][column];
            }
        }
    }

    let mut solution = vec![vec![0.0; columns]; size];
    for column in 0..columns {
        let mut forward = vec![0.0; size];
        for row in 0..size {
            let mut sum = right_hand_side[row][column];
            for k in 0..row {
                sum -= mass[row][k] * forward[k];
            }
            forward[row] = sum / mass[row][row];
        }
        for row in (0..size).rev() {
            let mut sum = forward[row];
            for k in (row + 1)..size {
                sum -= mass[k][row] * solution[k][column];
            }
            solution[row][column] = sum / mass[row][row];
        }
    }
    Ok(solution)
}

#[cfg(test)]
mod tests {
    use super::*;

    const TOLERANCE: Real = 1.0e-9;

    /// A strip whose two ends are refined differently: the master edge carries
    /// three control points along `v` (quadratic), the slave edge two (linear).
    ///
    /// Both patches span `y` from 0 to 2 on the plane `z = 0`, the master on
    /// `x ∈ [0, 1]` and the slave on `x ∈ [1, 2]`, so they meet at `x = 1`.
    fn refined_pair() -> (BSplinePatch, BSplinePatch) {
        let master = BSplinePatch::from_grid(
            &[
                vec![
                    Vec3::new(0.0, 0.0, 0.0),
                    Vec3::new(0.0, 1.0, 0.0),
                    Vec3::new(0.0, 2.0, 0.0),
                ],
                vec![
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(1.0, 1.0, 0.0),
                    Vec3::new(1.0, 2.0, 0.0),
                ],
            ],
            1,
            2,
        )
        .expect("a 2 by 3 net");

        let slave = BSplinePatch::from_grid(
            &[
                vec![Vec3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 2.0, 0.0)],
                vec![Vec3::new(2.0, 0.0, 0.0), Vec3::new(2.0, 2.0, 0.0)],
            ],
            1,
            1,
        )
        .expect("a 2 by 2 net");
        (master, slave)
    }

    #[test]
    fn mortar_rows_are_a_partition_of_unity() {
        let (master, slave) = refined_pair();
        let rows = mortar_rows(&slave, PatchEdge::Xi0, &master, PatchEdge::Xi1, TOLERANCE)
            .expect("the two edges are the same line");
        assert_eq!(rows.len(), 2);
        for row in &rows {
            assert_eq!(row.len(), 3);
            let sum: Real = row.iter().sum();
            assert!((sum - 1.0).abs() < 1.0e-12, "{rows:?}");
        }
    }

    #[test]
    fn mortar_reproduces_a_linear_field() {
        let (master, slave) = refined_pair();
        let rows = mortar_rows(&slave, PatchEdge::Xi0, &master, PatchEdge::Xi1, TOLERANCE)
            .expect("the two edges are the same line");

        // The master control points carry y = 0, 1, 2 along the seam. A linear
        // field is representable in both spaces, so the projection must return
        // the slave control points' own values: 0 and 2.
        let master_field = [0.0, 1.0, 2.0];
        let projected: Vec<Real> = rows
            .iter()
            .map(|row| {
                row.iter()
                    .zip(master_field)
                    .map(|(weight, value)| weight * value)
                    .sum()
            })
            .collect();
        assert!(
            (projected[0] - 0.0).abs() < 1.0e-12 && (projected[1] - 2.0).abs() < 1.0e-12,
            "{projected:?}"
        );

        // Sampling both traces confirms the whole curve, not just its ends.
        let slave_space = slave.space_v();
        let master_space = master.space_v();
        for step in 0..=8 {
            let t = step as Real / 8.0;
            let slave_trace: Real = (0..slave_space.n())
                .map(|index| slave_space.basis(index, t) * projected[index])
                .sum();
            let master_trace: Real = (0..master_space.n())
                .map(|index| master_space.basis(index, t) * master_field[index])
                .sum();
            assert!(
                (slave_trace - master_trace).abs() < 1.0e-12,
                "at {t}: {slave_trace} against {master_trace}"
            );
        }
    }

    #[test]
    fn a_matching_seam_is_the_identity() {
        let (master, _) = refined_pair();
        let rows = mortar_rows(&master, PatchEdge::Xi1, &master, PatchEdge::Xi1, TOLERANCE)
            .expect("an edge is itself");
        assert_eq!(rows.len(), 3);
        for (index, row) in rows.iter().enumerate() {
            for (column, &weight) in row.iter().enumerate() {
                let expected = if index == column { 1.0 } else { 0.0 };
                assert!((weight - expected).abs() < 1.0e-10, "{rows:?}");
            }
        }
    }

    #[test]
    fn a_point_on_an_edge_projects_to_its_parameter() {
        let (master, _) = refined_pair();
        // The master edge runs from (1, 0) to (1, 2), so its midpoint is
        // (1, 1).
        let parameter =
            project_on_edge(&master, PatchEdge::Xi1, Vec3::new(1.0, 1.0, 0.0), TOLERANCE)
                .expect("the midpoint lies on the edge");
        assert!((parameter - 0.5).abs() < 1.0e-12, "{parameter}");

        let weights = edge_weights(&master, PatchEdge::Xi1, parameter);
        let expected = [0.25, 0.5, 0.25];
        for (weight, want) in weights.iter().zip(expected) {
            assert!((weight - want).abs() < 1.0e-12, "{weights:?}");
        }
    }

    #[test]
    fn a_point_off_the_edge_does_not_project() {
        let (master, _) = refined_pair();
        assert_eq!(
            project_on_edge(&master, PatchEdge::Xi1, Vec3::new(1.5, 1.0, 0.0), TOLERANCE),
            None
        );
    }

    #[test]
    fn a_seam_that_is_not_one_curve_is_refused() {
        let (master, _) = refined_pair();
        // A patch whose seam edge sits one metre away.
        let elsewhere = BSplinePatch::from_grid(
            &[
                vec![Vec3::new(2.0, 0.0, 0.0), Vec3::new(2.0, 2.0, 0.0)],
                vec![Vec3::new(3.0, 0.0, 0.0), Vec3::new(3.0, 2.0, 0.0)],
            ],
            1,
            1,
        )
        .expect("a 2 by 2 net");
        assert_eq!(
            mortar_rows(
                &elsewhere,
                PatchEdge::Xi0,
                &master,
                PatchEdge::Xi1,
                TOLERANCE
            ),
            Err(TieError::NotTheSameCurve)
        );
    }
}
