//! Rational (NURBS) evaluation on top of the polynomial patch.
//!
//! A NURBS patch stores one weight per control point and evaluates
//! `R_A = N_A w_A / W`, where `W = Σ N_B w_B` is the weighted sum of the whole
//! polynomial basis. The derivatives follow from the quotient rule. A patch
//! without weights never enters this module, which keeps the polynomial path
//! free of the division.

use crate::math::Real;

/// Converts active polynomial basis values to rational ones in place.
///
/// Active weights are scaled by their maximum before summing so uniformly huge
/// or tiny finite weights cannot overflow or underflow intermediate values.
/// Every weight must be finite and positive, which
/// [`BSplinePatch::from_grid_weighted`](super::BSplinePatch::from_grid_weighted)
/// enforces at construction time.
pub(crate) fn rationalise_values(values: &mut [Real], weights: &[Real]) {
    debug_assert_eq!(values.len(), weights.len());
    let w_max = values
        .iter()
        .zip(weights)
        .filter(|(&v, _)| v != 0.0)
        .fold(0.0 as Real, |max_w, (_, &w)| max_w.max(w));
    debug_assert!(w_max > 0.0);

    let mut w_sum = 0.0;
    for (&v, &raw_w) in values.iter().zip(weights) {
        if v != 0.0 {
            w_sum += v * (raw_w / w_max);
        }
    }
    debug_assert!(w_sum > 0.0 && w_sum.is_finite());
    let inv = 1.0 / w_sum;
    for (v, &raw_w) in values.iter_mut().zip(weights) {
        if *v != 0.0 {
            *v = (*v * (raw_w / w_max)) * inv;
        }
    }
}

/// Converts active polynomial basis values and first parametric derivatives to
/// rational ones in place.
///
/// Uses `w_max` scaling and the reduced quotient rule
/// `dR = (dN * w - R * dW) / W` to avoid `weight * denominator` overflow.
pub(crate) fn rationalise_slices(
    values: &mut [Real],
    du: &mut [Real],
    dv: &mut [Real],
    weights: &[Real],
) {
    debug_assert_eq!(values.len(), du.len());
    debug_assert_eq!(values.len(), dv.len());
    debug_assert_eq!(values.len(), weights.len());

    let w_max = values
        .iter()
        .zip(du.iter())
        .zip(dv.iter())
        .zip(weights)
        .filter(|(((&v, &du), &dv), _)| v != 0.0 || du != 0.0 || dv != 0.0)
        .fold(0.0 as Real, |max_w, (_, &w)| max_w.max(w));
    debug_assert!(w_max > 0.0);

    let (mut w_sum, mut w_du, mut w_dv) = (0.0, 0.0, 0.0);
    for (((&v, &d_u), &d_v), &raw_w) in values.iter().zip(du.iter()).zip(dv.iter()).zip(weights) {
        if v == 0.0 && d_u == 0.0 && d_v == 0.0 {
            continue;
        }
        let w = raw_w / w_max;
        w_sum += v * w;
        w_du += d_u * w;
        w_dv += d_v * w;
    }
    debug_assert!(w_sum > 0.0 && w_sum.is_finite());
    let inv = 1.0 / w_sum;

    for (((v, d_u), d_v), &raw_w) in values
        .iter_mut()
        .zip(du.iter_mut())
        .zip(dv.iter_mut())
        .zip(weights)
    {
        if *v == 0.0 && *d_u == 0.0 && *d_v == 0.0 {
            continue;
        }
        let w = raw_w / w_max;
        let r = (*v * w) * inv;
        *v = r;
        *d_u = (*d_u * w - r * w_du) * inv;
        *d_v = (*d_v * w - r * w_dv) * inv;
    }
}

#[cfg(test)]
mod tests {
    use super::super::{BSplinePatch, SplineError};
    use crate::math::{Real, Vec3};

    /// A quarter cylinder of radius one: the middle control point sits at the
    /// corner with weight `1/√2`, which is what turns the two quadratic
    /// segments into an arc. The `v` direction is a straight extrusion.
    fn quarter_cylinder() -> BSplinePatch {
        let weight = 1.0 / (2.0 as Real).sqrt();
        let control = vec![
            vec![Vec3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 1.0)],
            vec![Vec3::new(1.0, 1.0, 0.0), Vec3::new(1.0, 1.0, 1.0)],
            vec![Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 1.0, 1.0)],
        ];
        let weights = vec![1.0, 1.0, weight, weight, 1.0, 1.0];
        BSplinePatch::from_grid_weighted(&control, &weights, 2, 1).expect("a valid rational net")
    }

    #[test]
    fn a_rational_arc_keeps_its_exact_radius() {
        let patch = quarter_cylinder();
        for step in 0..=20 {
            let u = step as Real / 20.0;
            for &v in &[0.0, 0.5, 1.0] {
                let point = patch.point(u, v);
                let radius = (point.x * point.x + point.y * point.y).sqrt();
                assert!(
                    (radius - 1.0).abs() < 1.0e-12,
                    "radius {radius} at ({u}, {v})"
                );
                assert!(
                    (point.z - v).abs() < 1.0e-12,
                    "height {} at v = {v}",
                    point.z
                );
            }
        }
    }

    #[test]
    fn rational_derivatives_match_a_finite_difference() {
        let patch = quarter_cylinder();
        let step = 1.0e-6;
        for &u in &[0.15, 0.4, 0.65, 0.9] {
            // Interior parameters only: a central difference at the domain
            // edge would evaluate the basis outside the patch.
            for &v in &[0.2, 0.5, 0.8] {
                let (du, dv) = patch.tangents(u, v);
                let difference_u =
                    (patch.point(u + step, v) - patch.point(u - step, v)) / (2.0 * step);
                let difference_v =
                    (patch.point(u, v + step) - patch.point(u, v - step)) / (2.0 * step);
                assert!(
                    (du - difference_u).norm() < 1.0e-7,
                    "du {du:?} against {difference_u:?} at ({u}, {v})"
                );
                assert!(
                    (dv - difference_v).norm() < 1.0e-7,
                    "dv {dv:?} against {difference_v:?} at ({u}, {v})"
                );
            }
        }
    }

    #[test]
    fn the_rational_basis_partitions_to_one() {
        let patch = quarter_cylinder();
        for step in 0..=10 {
            let u = step as Real / 10.0;
            for &v in &[0.0, 0.25, 1.0] {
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

    #[test]
    fn unit_weights_reproduce_the_polynomial_patch() {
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
        let polynomial = BSplinePatch::from_grid(&net, 2, 2).expect("a 3 by 3 net");
        let weighted =
            BSplinePatch::from_grid_weighted(&net, &[1.0; 9], 2, 2).expect("unit weights");

        for &u in &[0.0, 0.3, 0.5, 0.9, 1.0] {
            for &v in &[0.0, 0.6, 1.0] {
                assert!((polynomial.point(u, v) - weighted.point(u, v)).norm() < 1.0e-13);
                let (pu, pv) = polynomial.tangents(u, v);
                let (wu, wv) = weighted.tangents(u, v);
                assert!((pu - wu).norm() < 1.0e-13);
                assert!((pv - wv).norm() < 1.0e-13);
            }
        }
    }

    #[test]
    fn weights_must_match_the_net_and_be_positive() {
        let net = vec![vec![Vec3::ZERO, Vec3::X], vec![Vec3::Y, Vec3::Z]];
        assert_eq!(
            BSplinePatch::from_grid_weighted(&net, &[1.0, 1.0, 1.0], 1, 1),
            Err(SplineError::WeightCount {
                count: 3,
                expected: 4,
            })
        );
        for &bad in &[0.0, -1.0, Real::NAN, Real::INFINITY, Real::NEG_INFINITY] {
            assert!(
                matches!(
                    BSplinePatch::from_grid_weighted(&net, &[1.0, bad, 1.0, 1.0], 1, 1),
                    Err(SplineError::InvalidWeight { index: 1 })
                ),
                "weight {bad} was accepted"
            );
        }
    }

    #[test]
    fn out_of_domain_and_nan_rational_eval() {
        let patch = quarter_cylinder();
        for &(u, v) in &[(-0.1, 0.5), (1.1, 0.5), (0.5, -0.1), (0.5, 1.1)] {
            assert!(patch.local_basis(u, v).is_none());
            let basis = patch.basis(u, v);
            assert!(basis.values.iter().all(|&x| x == 0.0));
            assert!(basis.du.iter().all(|&x| x == 0.0));
            assert!(basis.dv.iter().all(|&x| x == 0.0));
            assert_eq!(patch.point(u, v), Vec3::ZERO);
            assert_eq!(patch.tangents(u, v), (Vec3::ZERO, Vec3::ZERO));
        }
        for &(u, v) in &[(Real::NAN, 0.5), (0.5, Real::NAN)] {
            assert!(patch.local_basis(u, v).is_none());
            let basis = patch.basis(u, v);
            assert!(basis.values.iter().all(|x| x.is_nan()));
            assert!(patch.point(u, v).x.is_nan());
        }
    }

    #[test]
    fn extreme_uniform_weights_stay_finite_and_exact() {
        let base = quarter_cylinder();
        let base_weights = base.weights().expect("rational patch");
        for &scale in &[1.0e200, 1.0e-200] {
            let scaled_weights: Vec<Real> = base_weights.iter().map(|&w| w * scale).collect();
            let scaled =
                BSplinePatch::from_grid_weighted(base.control_net(), &scaled_weights, 2, 1)
                    .expect("scaled finite positive weights");
            for &u in &[0.0, 0.3, 0.5, 0.9, 1.0] {
                for &v in &[0.0, 0.4, 1.0] {
                    assert!((scaled.point(u, v) - base.point(u, v)).norm() < 1.0e-12);
                    let (bu, bv) = base.tangents(u, v);
                    let (su, sv) = scaled.tangents(u, v);
                    assert!((su - bu).norm() < 1.0e-12);
                    assert!((sv - bv).norm() < 1.0e-12);
                }
            }
        }
    }

    #[test]
    fn weighted_derivatives_match_fd_on_non_uniform_knots() {
        let net = vec![
            vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 2.0, 0.3)],
            vec![Vec3::new(1.0, 0.4, 0.0), Vec3::new(1.0, 2.1, 0.5)],
            vec![Vec3::new(2.0, 0.2, 0.4), Vec3::new(2.0, 2.3, 0.1)],
            vec![Vec3::new(4.0, 0.0, 0.0), Vec3::new(4.0, 2.0, 0.0)],
        ];
        let weights = [1.0, 1.0, 0.7, 0.8, 1.5, 1.2, 1.0, 1.0];
        let patch = BSplinePatch::from_knots_weighted(
            &net,
            &weights,
            vec![0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
        )
        .expect("non-uniform weighted strip");
        let step = 1.0e-6;
        for &u in &[0.12, 0.45, 0.8] {
            for &v in &[0.25, 0.7] {
                let (du, dv) = patch.tangents(u, v);
                let fd_u = (patch.point(u + step, v) - patch.point(u - step, v)) / (2.0 * step);
                let fd_v = (patch.point(u, v + step) - patch.point(u, v - step)) / (2.0 * step);
                assert!(
                    (du - fd_u).norm() < 1.0e-7,
                    "du {du:?} vs {fd_u:?} at ({u}, {v})"
                );
                assert!(
                    (dv - fd_v).norm() < 1.0e-7,
                    "dv {dv:?} vs {fd_v:?} at ({u}, {v})"
                );
            }
        }
    }
}
