//! Tensor-product B-spline patches over a rectangular control net.

use std::fmt;

use super::nurbs::{rationalise_slices, rationalise_values};
use super::BSplineSpace;
use crate::math::{Real, Vec3};
use crate::model::PatchDirection;

/// Basis values and first parametric derivatives at one point of a patch.
///
/// Every vector is `n_u * n_v` long and row-major in the control net, so
/// `iu * n_v + iv` names control point `(iu, iv)`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PatchBasis {
    /// `N_A(u, v)`.
    pub values: Vec<Real>,
    /// `∂N_A/∂u`.
    pub du: Vec<Real>,
    /// `∂N_A/∂v`.
    pub dv: Vec<Real>,
}

/// Active basis values and first parametric derivatives on one knot span.
///
/// Holds only the `(p_u + 1) * (p_v + 1)` potentially non-zero functions
/// starting at `(first_u, first_v)`, row-major within the local window.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LocalPatchBasis {
    /// First active control-point index in `u` (`span_u - p_u`).
    pub first_u: usize,
    /// First active control-point index in `v` (`span_v - p_v`).
    pub first_v: usize,
    /// Number of active functions in `u` (`p_u + 1`).
    pub n_local_u: usize,
    /// Number of active functions in `v` (`p_v + 1`).
    pub n_local_v: usize,
    /// Total control points along `v` in the owning patch, for global indexing.
    pub n_v: usize,
    /// Active `N_A(u, v)` (or `R_A(u, v)` for rational patches).
    pub values: Vec<Real>,
    /// Active `∂N_A/∂u` (or `∂R_A/∂u`).
    pub du: Vec<Real>,
    /// Active `∂N_A/∂v` (or `∂R_A/∂v`).
    pub dv: Vec<Real>,
}

impl LocalPatchBasis {
    /// Iterates over `(global_index, value, du, dv)` for every active control point.
    pub fn iter(&self) -> impl Iterator<Item = (usize, Real, Real, Real)> + '_ {
        (0..self.n_local_u).flat_map(move |ou| {
            let global_row = (self.first_u + ou) * self.n_v + self.first_v;
            let local_row = ou * self.n_local_v;
            (0..self.n_local_v).map(move |ov| {
                let local = local_row + ov;
                (
                    global_row + ov,
                    self.values[local],
                    self.du[local],
                    self.dv[local],
                )
            })
        })
    }
}

/// Why a control net cannot define a patch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SplineError {
    /// The net is empty or its rows have different lengths.
    RaggedControlNet,
    /// A direction has no more control points than its degree.
    TooFewControlPoints {
        /// The direction that failed.
        direction: PatchDirection,
        /// Control points available.
        count: usize,
        /// Requested degree.
        degree: usize,
    },
    /// The weight count differs from the number of control points.
    WeightCount {
        /// Weights supplied.
        count: usize,
        /// Control points in the net.
        expected: usize,
    },
    /// A weight is zero, negative or not finite.
    InvalidWeight {
        /// Flat control-point index, row-major.
        index: usize,
    },
    /// A knot vector has the wrong length for its degree and basis count.
    KnotCount {
        /// Knots supplied.
        knots: usize,
        /// Requested degree.
        degree: usize,
    },
    /// A knot vector has the wrong length for its control-net dimension.
    KnotCountMismatch {
        /// The direction that failed.
        direction: PatchDirection,
        /// Knots supplied.
        knots: usize,
        /// Control points in that direction.
        control_points: usize,
    },
    /// A knot is not finite, or the vector decreases.
    KnotsNotIncreasing,
    /// The knot vector is not clamped at both ends.
    KnotsNotClamped,
    /// The parametric domain has zero width (`knots[n] <= knots[degree]`).
    DegenerateDomain,
    /// A knot has multiplicity greater than `degree + 1`.
    ExcessKnotMultiplicity,
    /// A surface patch direction requested degree zero.
    ZeroDegree {
        /// The direction that failed.
        direction: PatchDirection,
    },
    /// A control point contains a non-finite coordinate.
    NonFiniteControlPoint {
        /// Row index along `u`.
        iu: usize,
        /// Column index along `v`.
        iv: usize,
    },
}

impl fmt::Display for SplineError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::RaggedControlNet => {
                write!(f, "control net is empty or its rows differ in length")
            }
            Self::TooFewControlPoints {
                direction,
                count,
                degree,
            } => write!(
                f,
                "{} direction has {count} control points for degree {degree}",
                direction.as_str()
            ),
            Self::WeightCount { count, expected } => {
                write!(f, "{count} weights for {expected} control points")
            }
            Self::InvalidWeight { index } => {
                write!(f, "weight {index} is not finite and positive")
            }
            Self::KnotCount { knots, degree } => {
                write!(f, "{knots} knots cannot carry degree {degree}")
            }
            Self::KnotCountMismatch {
                direction,
                knots,
                control_points,
            } => write!(
                f,
                "{} direction has {knots} knots for {control_points} control points",
                direction.as_str()
            ),
            Self::KnotsNotIncreasing => {
                write!(f, "a knot is not finite or the knot vector decreases")
            }
            Self::KnotsNotClamped => write!(f, "the knot vector is not clamped at both ends"),
            Self::DegenerateDomain => write!(f, "parametric domain has zero width"),
            Self::ExcessKnotMultiplicity => {
                write!(f, "knot multiplicity exceeds degree + 1")
            }
            Self::ZeroDegree { direction } => {
                write!(f, "{} direction must have degree >= 1", direction.as_str())
            }
            Self::NonFiniteControlPoint { iu, iv } => {
                write!(f, "control point ({iu}, {iv}) is not finite")
            }
        }
    }
}

impl std::error::Error for SplineError {}

fn validate_net(control: &[Vec<Vec3>]) -> Result<usize, SplineError> {
    let columns = control.first().ok_or(SplineError::RaggedControlNet)?.len();
    if columns == 0 || control.iter().any(|row| row.len() != columns) {
        return Err(SplineError::RaggedControlNet);
    }
    for (iu, row) in control.iter().enumerate() {
        for (iv, point) in row.iter().enumerate() {
            if !(point.x.is_finite() && point.y.is_finite() && point.z.is_finite()) {
                return Err(SplineError::NonFiniteControlPoint { iu, iv });
            }
        }
    }
    Ok(columns)
}

/// A clamped tensor-product B-spline patch.
#[derive(Clone, Debug, PartialEq)]
pub struct BSplinePatch {
    u: BSplineSpace,
    v: BSplineSpace,
    control: Vec<Vec<Vec3>>,
    /// One weight per control point, row-major, or `None` for a polynomial
    /// patch.
    weights: Option<Vec<Real>>,
}

impl BSplinePatch {
    /// Builds a patch from a rectangular control net and the two degrees.
    ///
    /// Each direction uses the clamped open-uniform knots from
    /// [`BSplineSpace::open_uniform`].
    pub fn from_grid(
        control: &[Vec<Vec3>],
        degree_u: usize,
        degree_v: usize,
    ) -> Result<Self, SplineError> {
        let columns = validate_net(control)?;
        if degree_u == 0 {
            return Err(SplineError::ZeroDegree {
                direction: PatchDirection::U,
            });
        }
        if degree_v == 0 {
            return Err(SplineError::ZeroDegree {
                direction: PatchDirection::V,
            });
        }
        if control.len() <= degree_u {
            return Err(SplineError::TooFewControlPoints {
                direction: PatchDirection::U,
                count: control.len(),
                degree: degree_u,
            });
        }
        if columns <= degree_v {
            return Err(SplineError::TooFewControlPoints {
                direction: PatchDirection::V,
                count: columns,
                degree: degree_v,
            });
        }
        Ok(Self {
            u: BSplineSpace::open_uniform(degree_u, control.len()),
            v: BSplineSpace::open_uniform(degree_v, columns),
            control: control.to_vec(),
            weights: None,
        })
    }

    /// Builds a patch from a rectangular control net and its two knot vectors.
    ///
    /// Each degree follows from its knot vector and the control-net dimension.
    /// A patch with interior knots therefore keeps them; [`from_grid`] would
    /// replace them with the open-uniform vector of the same size, which is a
    /// different surface.
    ///
    /// [`from_grid`]: BSplinePatch::from_grid
    pub fn from_knots(
        control: &[Vec<Vec3>],
        knots_u: Vec<Real>,
        knots_v: Vec<Real>,
    ) -> Result<Self, SplineError> {
        let columns = validate_net(control)?;
        let degree_u = BSplineSpace::degree_for(&knots_u, control.len()).ok_or(
            SplineError::KnotCountMismatch {
                direction: PatchDirection::U,
                knots: knots_u.len(),
                control_points: control.len(),
            },
        )?;
        let degree_v =
            BSplineSpace::degree_for(&knots_v, columns).ok_or(SplineError::KnotCountMismatch {
                direction: PatchDirection::V,
                knots: knots_v.len(),
                control_points: columns,
            })?;
        if degree_u == 0 {
            return Err(SplineError::ZeroDegree {
                direction: PatchDirection::U,
            });
        }
        if degree_v == 0 {
            return Err(SplineError::ZeroDegree {
                direction: PatchDirection::V,
            });
        }
        Ok(Self {
            u: BSplineSpace::from_knots(degree_u, knots_u)?,
            v: BSplineSpace::from_knots(degree_v, knots_v)?,
            control: control.to_vec(),
            weights: None,
        })
    }

    /// Builds a rational patch from its control net, weights and knots.
    pub fn from_knots_weighted(
        control: &[Vec<Vec3>],
        weights: &[Real],
        knots_u: Vec<Real>,
        knots_v: Vec<Real>,
    ) -> Result<Self, SplineError> {
        let mut patch = Self::from_knots(control, knots_u, knots_v)?;
        patch.attach_weights(weights)?;
        Ok(patch)
    }

    /// Builds a rational patch: the same clamped spaces and control net, with
    /// one weight per control point.
    ///
    /// Weights are row-major like the net, `iu * n_v + iv`, and must be finite
    /// and positive. A zero or negative weight would let the weighted sum
    /// vanish inside the patch, and the rational point with it.
    pub fn from_grid_weighted(
        control: &[Vec<Vec3>],
        weights: &[Real],
        degree_u: usize,
        degree_v: usize,
    ) -> Result<Self, SplineError> {
        let mut patch = Self::from_grid(control, degree_u, degree_v)?;
        patch.attach_weights(weights)?;
        Ok(patch)
    }

    fn attach_weights(&mut self, weights: &[Real]) -> Result<(), SplineError> {
        if weights.len() != self.n_cp() {
            return Err(SplineError::WeightCount {
                count: weights.len(),
                expected: self.n_cp(),
            });
        }
        if let Some(index) = weights.iter().position(|&w| !(w.is_finite() && w > 0.0)) {
            return Err(SplineError::InvalidWeight { index });
        }
        self.weights = Some(weights.to_vec());
        Ok(())
    }

    /// Basis in the `u` direction.
    pub fn space_u(&self) -> &BSplineSpace {
        &self.u
    }

    /// Basis in the `v` direction.
    pub fn space_v(&self) -> &BSplineSpace {
        &self.v
    }

    /// Control points along `u`.
    pub fn n_u(&self) -> usize {
        self.u.n()
    }

    /// Control points along `v`.
    pub fn n_v(&self) -> usize {
        self.v.n()
    }

    /// Total control points, `n_u * n_v`.
    pub fn n_cp(&self) -> usize {
        self.n_u() * self.n_v()
    }

    /// The control net, one row of control points per `u` index.
    pub fn control_net(&self) -> &[Vec<Vec3>] {
        &self.control
    }

    /// Weights for a rational patch, row-major, or `None` for a polynomial patch.
    pub fn weights(&self) -> Option<&[Real]> {
        self.weights.as_deref()
    }

    /// Returns `true` when the patch carries rational NURBS weights.
    pub fn is_rational(&self) -> bool {
        self.weights.is_some()
    }

    /// Parametric domain `((u0, u1), (v0, v1))`.
    pub fn domain(&self) -> ((Real, Real), (Real, Real)) {
        (self.u.domain(), self.v.domain())
    }

    /// Active basis values and first parametric derivatives at `(u, v)`.
    ///
    /// Evaluates only the `(p_u + 1) * (p_v + 1)` non-zero functions on the
    /// active knot span. Returns `None` outside the domain or for `NaN`.
    pub fn local_basis(&self, u: Real, v: Real) -> Option<LocalPatchBasis> {
        let (first_u, ders_u) = self.u.active_basis_derivatives(u, 1)?;
        let (first_v, ders_v) = self.v.active_basis_derivatives(v, 1)?;
        let n_local_u = ders_u[0].len();
        let n_local_v = ders_v[0].len();
        let total = n_local_u * n_local_v;
        let mut values = Vec::with_capacity(total);
        let mut du = Vec::with_capacity(total);
        let mut dv = Vec::with_capacity(total);
        for (&nu, &dnu) in ders_u[0].iter().zip(&ders_u[1]) {
            for (&nv, &dnv) in ders_v[0].iter().zip(&ders_v[1]) {
                values.push(nu * nv);
                du.push(dnu * nv);
                dv.push(nu * dnv);
            }
        }
        let n_v = self.n_v();
        if let Some(weights) = &self.weights {
            let mut local_weights = Vec::with_capacity(total);
            for ou in 0..n_local_u {
                let row = (first_u + ou) * n_v + first_v;
                local_weights.extend_from_slice(&weights[row..row + n_local_v]);
            }
            rationalise_slices(&mut values, &mut du, &mut dv, &local_weights);
        }
        Some(LocalPatchBasis {
            first_u,
            first_v,
            n_local_u,
            n_local_v,
            n_v,
            values,
            du,
            dv,
        })
    }

    /// Basis values and first parametric derivatives at `(u, v)`.
    ///
    /// Rational when the patch carries weights, polynomial otherwise. Finite
    /// out-of-domain parameters return zeroed vectors; `NaN` parameters
    /// propagate `NaN`.
    pub fn basis(&self, u: Real, v: Real) -> PatchBasis {
        let size = self.n_cp();
        if u.is_nan() || v.is_nan() {
            return PatchBasis {
                values: vec![Real::NAN; size],
                du: vec![Real::NAN; size],
                dv: vec![Real::NAN; size],
            };
        }
        let mut basis = PatchBasis {
            values: vec![0.0; size],
            du: vec![0.0; size],
            dv: vec![0.0; size],
        };
        if let Some(local) = self.local_basis(u, v) {
            for (index, value, d_u, d_v) in local.iter() {
                basis.values[index] = value;
                basis.du[index] = d_u;
                basis.dv[index] = d_v;
            }
        }
        basis
    }

    /// The patch map `x(u, v)`.
    pub fn point(&self, u: Real, v: Real) -> Vec3 {
        if u.is_nan() || v.is_nan() {
            return Vec3::new(Real::NAN, Real::NAN, Real::NAN);
        }
        let Some((first_u, bu)) = self.u.active_basis(u) else {
            return Vec3::ZERO;
        };
        let Some((first_v, bv)) = self.v.active_basis(v) else {
            return Vec3::ZERO;
        };
        let mut values = Vec::with_capacity(bu.len() * bv.len());
        for &nu in &bu {
            for &nv in &bv {
                values.push(nu * nv);
            }
        }
        if let Some(weights) = &self.weights {
            let n_v = self.n_v();
            let mut local_weights = Vec::with_capacity(values.len());
            for ou in 0..bu.len() {
                let row = (first_u + ou) * n_v + first_v;
                local_weights.extend_from_slice(&weights[row..row + bv.len()]);
            }
            rationalise_values(&mut values, &local_weights);
        }
        let mut sum = Vec3::ZERO;
        let mut k = 0;
        for ou in 0..bu.len() {
            for ov in 0..bv.len() {
                sum = sum + self.control[first_u + ou][first_v + ov] * values[k];
                k += 1;
            }
        }
        sum
    }

    /// Evaluates `(x, ∂x/∂u, ∂x/∂v)` in a single pass over the active span.
    pub fn eval(&self, u: Real, v: Real) -> (Vec3, Vec3, Vec3) {
        if u.is_nan() || v.is_nan() {
            let nan = Vec3::new(Real::NAN, Real::NAN, Real::NAN);
            return (nan, nan, nan);
        }
        let Some(local) = self.local_basis(u, v) else {
            return (Vec3::ZERO, Vec3::ZERO, Vec3::ZERO);
        };
        let mut point = Vec3::ZERO;
        let mut du = Vec3::ZERO;
        let mut dv = Vec3::ZERO;
        let mut k = 0;
        for ou in 0..local.n_local_u {
            for ov in 0..local.n_local_v {
                let cp = self.control[local.first_u + ou][local.first_v + ov];
                point = point + cp * local.values[k];
                du = du + cp * local.du[k];
                dv = dv + cp * local.dv[k];
                k += 1;
            }
        }
        (point, du, dv)
    }

    /// The two parametric tangents `(∂x/∂u, ∂x/∂v)`.
    pub fn tangents(&self, u: Real, v: Real) -> (Vec3, Vec3) {
        let (_, du, dv) = self.eval(u, v);
        (du, dv)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bilinear_net() -> Vec<Vec<Vec3>> {
        vec![
            vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 2.0, 0.0)],
            vec![Vec3::new(3.0, 0.0, 0.0), Vec3::new(3.0, 2.0, 0.0)],
        ]
    }

    #[test]
    fn a_bilinear_patch_reproduces_its_control_grid() {
        let patch = BSplinePatch::from_grid(&bilinear_net(), 1, 1).expect("a 2 by 2 net");
        assert_eq!(patch.domain(), ((0.0, 1.0), (0.0, 1.0)));
        assert_eq!(patch.point(0.0, 0.0), Vec3::new(0.0, 0.0, 0.0));
        assert_eq!(patch.point(1.0, 0.0), Vec3::new(3.0, 0.0, 0.0));
        assert_eq!(patch.point(0.0, 1.0), Vec3::new(0.0, 2.0, 0.0));
        assert_eq!(patch.point(1.0, 1.0), Vec3::new(3.0, 2.0, 0.0));

        let centre = patch.point(0.5, 0.5);
        assert!((centre - Vec3::new(1.5, 1.0, 0.0)).norm() < 1.0e-12);

        let (du, dv) = patch.tangents(0.3, 0.7);
        assert!((du - Vec3::new(3.0, 0.0, 0.0)).norm() < 1.0e-12);
        assert!((dv - Vec3::new(0.0, 2.0, 0.0)).norm() < 1.0e-12);
    }

    #[test]
    fn the_patch_basis_partitions_to_one() {
        let net = vec![
            vec![
                Vec3::ZERO,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 2.0, 0.0),
            ],
            vec![
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(1.0, 1.0, 1.0),
                Vec3::new(1.0, 2.0, 0.0),
            ],
            vec![
                Vec3::new(2.0, 0.0, 0.0),
                Vec3::new(2.0, 1.0, 0.0),
                Vec3::new(2.0, 2.0, 0.0),
            ],
        ];
        let patch = BSplinePatch::from_grid(&net, 2, 2).expect("a 3 by 3 net");
        for &u in &[0.0, 0.2, 0.5, 0.8, 1.0] {
            for &v in &[0.0, 0.35, 1.0] {
                let basis = patch.basis(u, v);
                let values: Real = basis.values.iter().sum();
                let du: Real = basis.du.iter().sum();
                let dv: Real = basis.dv.iter().sum();
                assert!((values - 1.0).abs() < 1.0e-12, "sum {values} at ({u}, {v})");
                assert!(du.abs() < 1.0e-10, "du sum {du} at ({u}, {v})");
                assert!(dv.abs() < 1.0e-10, "dv sum {dv} at ({u}, {v})");
            }
        }
    }

    /// A quadratic strip whose interior knot sits at a quarter, not a half.
    fn non_uniform_strip() -> (Vec<Vec<Vec3>>, Vec<Real>, Vec<Real>) {
        let net = vec![
            vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 2.0, 0.0)],
            vec![Vec3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 2.0, 0.0)],
            vec![Vec3::new(2.0, 0.0, 0.0), Vec3::new(2.0, 2.0, 0.0)],
            vec![Vec3::new(4.0, 0.0, 0.0), Vec3::new(4.0, 2.0, 0.0)],
        ];
        (
            net,
            vec![0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
        )
    }

    #[test]
    fn a_patch_keeps_the_knots_it_was_given() {
        let (net, knots_u, knots_v) = non_uniform_strip();
        let patch = BSplinePatch::from_knots(&net, knots_u.clone(), knots_v.clone())
            .expect("four rows for a quadratic u and two columns for a linear v");

        assert_eq!(patch.space_u().knots(), knots_u.as_slice());
        assert_eq!(patch.space_v().knots(), knots_v.as_slice());
        assert_eq!(patch.space_u().degree(), 2);
        assert_eq!(patch.space_v().degree(), 1);
        assert_eq!(patch.n_u(), 4);
        assert_eq!(patch.n_v(), 2);

        for &u in &[0.0, 0.1, 0.25, 0.6, 1.0] {
            let basis = patch.basis(u, 0.5);
            let sum: Real = basis.values.iter().sum();
            assert!((sum - 1.0).abs() < 1.0e-12, "sum {sum} at u = {u}");
        }

        // The same net with open-uniform knots puts the interior knot at a
        // half, so the two patches are different surfaces.
        let uniform = BSplinePatch::from_grid(&net, 2, 1).expect("a 4 by 2 net");
        assert_eq!(
            uniform.space_u().knots(),
            &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]
        );
        let difference = [0.0, 0.1, 0.25, 0.4]
            .iter()
            .map(|&u| (patch.point(u, 0.5).x - uniform.point(u, 0.5).x).abs())
            .fold(0.0 as Real, Real::max);
        assert!(difference > 1.0e-3, "the two patches agree to {difference}");
    }

    #[test]
    fn a_bad_knot_vector_is_rejected() {
        let (net, _, knots_v) = non_uniform_strip();
        let v = knots_v.clone();
        assert_eq!(
            BSplinePatch::from_knots(&net, vec![0.0, 0.0, 0.0, 0.5, 0.25, 1.0, 1.0], v.clone()),
            Err(SplineError::KnotsNotIncreasing)
        );
        assert_eq!(
            BSplinePatch::from_knots(&net, vec![0.0, 0.0, 0.1, 0.25, 1.0, 1.0, 1.0], v.clone()),
            Err(SplineError::KnotsNotClamped)
        );
        assert_eq!(
            BSplinePatch::from_knots(&net, vec![0.0, 0.0, 1.0, 1.0], v.clone()),
            Err(SplineError::KnotCountMismatch {
                direction: PatchDirection::U,
                knots: 4,
                control_points: 4,
            })
        );
        assert_eq!(
            BSplinePatch::from_knots(
                &net,
                vec![0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0],
                vec![0.0, 1.0]
            ),
            Err(SplineError::KnotCountMismatch {
                direction: PatchDirection::V,
                knots: 2,
                control_points: 2,
            })
        );
    }

    #[test]
    fn a_weighted_patch_from_knots_validates_its_weights() {
        let (net, knots_u, knots_v) = non_uniform_strip();
        let good =
            BSplinePatch::from_knots_weighted(&net, &[1.0; 8], knots_u.clone(), knots_v.clone())
                .expect("eight unit weights for eight control points");
        let plain = BSplinePatch::from_knots(&net, knots_u.clone(), knots_v.clone()).unwrap();
        assert!((good.point(0.3, 0.4) - plain.point(0.3, 0.4)).norm() < 1.0e-12);

        assert_eq!(
            BSplinePatch::from_knots_weighted(&net, &[1.0; 3], knots_u.clone(), knots_v.clone()),
            Err(SplineError::WeightCount {
                count: 3,
                expected: 8,
            })
        );
        let mut weights = vec![1.0; 8];
        weights[5] = 0.0;
        assert_eq!(
            BSplinePatch::from_knots_weighted(&net, &weights, knots_u, knots_v),
            Err(SplineError::InvalidWeight { index: 5 })
        );
    }

    #[test]
    fn a_ragged_or_undersized_net_is_rejected() {
        let empty: Vec<Vec<Vec3>> = Vec::new();
        assert_eq!(
            BSplinePatch::from_grid(&empty, 1, 1),
            Err(SplineError::RaggedControlNet)
        );

        let ragged = vec![vec![Vec3::ZERO], vec![Vec3::ZERO, Vec3::X]];
        assert_eq!(
            BSplinePatch::from_grid(&ragged, 1, 1),
            Err(SplineError::RaggedControlNet)
        );

        let single = vec![vec![Vec3::ZERO]];
        assert!(matches!(
            BSplinePatch::from_grid(&single, 1, 1),
            Err(SplineError::TooFewControlPoints {
                direction: PatchDirection::U,
                ..
            })
        ));
    }

    #[test]
    fn non_finite_control_points_and_zero_degree_are_rejected() {
        let mut bad = bilinear_net();
        bad[1][0] = Vec3::new(1.0, Real::NAN, 0.0);
        assert_eq!(
            BSplinePatch::from_grid(&bad, 1, 1),
            Err(SplineError::NonFiniteControlPoint { iu: 1, iv: 0 })
        );
        assert_eq!(
            BSplinePatch::from_grid(&bilinear_net(), 0, 1),
            Err(SplineError::ZeroDegree {
                direction: PatchDirection::U,
            })
        );
        assert_eq!(
            BSplinePatch::from_knots(
                &bilinear_net(),
                vec![0.0, 0.5, 1.0],
                vec![0.0, 0.0, 1.0, 1.0]
            ),
            Err(SplineError::ZeroDegree {
                direction: PatchDirection::U,
            })
        );
    }

    #[test]
    fn local_basis_and_eval_agree_with_full_basis() {
        let (net, knots_u, knots_v) = non_uniform_strip();
        let patch = BSplinePatch::from_knots(&net, knots_u, knots_v).unwrap();
        let (u, v) = (0.37, 0.62);
        let full = patch.basis(u, v);
        let local = patch.local_basis(u, v).expect("in domain");
        assert_eq!(local.values.len(), 3 * 2);
        for (index, value, d_u, d_v) in local.iter() {
            assert!((full.values[index] - value).abs() < 1.0e-13);
            assert!((full.du[index] - d_u).abs() < 1.0e-13);
            assert!((full.dv[index] - d_v).abs() < 1.0e-13);
        }
        let (pt, du, dv) = patch.eval(u, v);
        assert!((pt - patch.point(u, v)).norm() < 1.0e-13);
        let (t_u, t_v) = patch.tangents(u, v);
        assert!((du - t_u).norm() < 1.0e-13);
        assert!((dv - t_v).norm() < 1.0e-13);
    }
}
