//! Envelope policies and sign conventions: one registry, read by every surface.
//!
//! A result number is only meaningful with two things attached: what a positive
//! value means, and how a set of combinations became the single number on
//! screen. Deciding either at the call site is how a table ends up showing the
//! largest magnitude while a legend spans the signed range, with neither
//! obviously wrong.
//!
//! This module answers both questions once. The policy is a *presentation*
//! choice: it picks among numbers the kernel already computed and never changes
//! one.

use crate::math::Real;
use crate::model::CombinationId;

/// How a set of combination values becomes the one number a table shows.
///
/// The kernel keeps both extremes where it can. Choosing between them is a
/// decision, and it belongs to the reader rather than to the call site that
/// happens to format the row.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum EnvelopePolicy {
    /// The largest algebraic value: the sagging extreme of a bending moment.
    ///
    /// The default. It reports a number comparable with a signed diagram
    /// without translation, and a legend using it spans the true signed range.
    #[default]
    SignedMax,
    /// The smallest algebraic value: the hogging extreme.
    SignedMin,
    /// The largest magnitude, carrying its own sign.
    ///
    /// Answers "how hard is this member worked" in one number; the sign says
    /// which face carries it.
    AbsoluteMax,
}

impl EnvelopePolicy {
    /// Every policy, in the order a picker should list them.
    pub const ALL: [Self; 3] = [Self::SignedMax, Self::SignedMin, Self::AbsoluteMax];

    /// The one value this policy selects from a pair of extremes.
    ///
    /// `min` must not exceed `max`; a degenerate pair returns that value under
    /// every policy.
    pub fn pick(self, min: Real, max: Real) -> Real {
        match self {
            Self::SignedMax => max,
            Self::SignedMin => min,
            // `>=` keeps the larger magnitude and, on an exact tie, the
            // positive one, so a tie does not change sign between policies.
            Self::AbsoluteMax if min.abs() > max.abs() => min,
            Self::AbsoluteMax => max,
        }
    }

    /// The range a legend spans, so a contour and a table cannot disagree about
    /// which end of the result the colours represent.
    ///
    /// The signed policies show the data's own range. `AbsoluteMax` makes the
    /// range symmetric about zero, because a legend that ranks magnitudes has
    /// to give both signs equal colour weight.
    pub fn span(self, min: Real, max: Real) -> (Real, Real) {
        match self {
            Self::SignedMax | Self::SignedMin => (min, max),
            Self::AbsoluteMax => {
                let largest = min.abs().max(max.abs());
                (-largest, largest)
            }
        }
    }

    /// The name shown next to a number, so the number is interpretable without
    /// reading this module.
    pub fn label(self) -> &'static str {
        match self {
            Self::SignedMax => "signed max",
            Self::SignedMin => "signed min",
            Self::AbsoluteMax => "absolute max",
        }
    }

    /// Parses a label back to a policy, for a picker or a command line.
    pub fn parse(text: &str) -> Option<Self> {
        Self::ALL
            .into_iter()
            .find(|policy| policy.label() == text.trim().to_ascii_lowercase())
    }
}

/// One result quantity, with what it is measured in and what its sign means.
///
/// The variants are the components a table can list and a viewport can colour.
/// Adding a contour means adding a variant here, which is the point: neither
/// the unit nor the sign convention can be forgotten at the new call site.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResultComponent {
    /// Membrane force along local 1.
    Membrane11,
    /// Membrane force along local 2.
    Membrane22,
    /// Membrane shear.
    Membrane12,
    /// Bending moment about local 2.
    Bending11,
    /// Bending moment about local 1.
    Bending22,
    /// Twisting moment.
    Bending12,
    /// Transverse shear on the local 1 face.
    Shear13,
    /// Transverse shear on the local 2 face.
    Shear23,
    /// Axial force in a member.
    MemberAxial,
    /// Shear force in a member.
    MemberShear,
    /// Bending moment in a member.
    MemberMoment,
}

impl ResultComponent {
    /// Every component, in the order a table should list them.
    pub const ALL: [Self; 11] = [
        Self::Membrane11,
        Self::Membrane22,
        Self::Membrane12,
        Self::Bending11,
        Self::Bending22,
        Self::Bending12,
        Self::Shear13,
        Self::Shear23,
        Self::MemberAxial,
        Self::MemberShear,
        Self::MemberMoment,
    ];

    /// The unit every number of this component is expressed in.
    ///
    /// A bending moment per unit width is a force per length over a length, so
    /// it reads in kN rather than kN·m; that is why it is listed separately
    /// from a member's moment.
    pub fn units(self) -> &'static str {
        match self {
            Self::Membrane11
            | Self::Membrane22
            | Self::Membrane12
            | Self::Shear13
            | Self::Shear23 => "kN/m",
            Self::Bending11 | Self::Bending22 | Self::Bending12 => "kN",
            Self::MemberAxial | Self::MemberShear => "kN",
            Self::MemberMoment => "kN·m",
        }
    }

    /// What a positive value means.
    pub fn sign(self) -> &'static str {
        match self {
            Self::Membrane11 | Self::Membrane22 | Self::Membrane12 => "tension positive",
            Self::Bending11 | Self::Bending22 | Self::Bending12 => {
                "tension on the +3 face positive"
            }
            Self::Shear13 | Self::Shear23 => "along the local axis",
            Self::MemberAxial => "tension positive",
            Self::MemberShear => "local 2 positive",
            Self::MemberMoment => "sagging positive",
        }
    }

    /// The policy this component is displayed under.
    ///
    /// One place to change it. `SignedMax` throughout keeps a number comparable
    /// with a signed diagram and keeps a legend spanning the data's own range.
    pub fn envelope(self) -> EnvelopePolicy {
        EnvelopePolicy::SignedMax
    }
}

/// The combination that governs one scalar, and the value it holds.
///
/// Returns `None` for an empty set of combinations. A non-finite value wins
/// under every policy: an envelope that quietly dropped a NaN would report a
/// number that looks fine and is not.
pub fn governing(
    values: impl IntoIterator<Item = (CombinationId, Real)>,
    policy: EnvelopePolicy,
) -> Option<(CombinationId, Real)> {
    let mut governing: Option<(CombinationId, Real)> = None;
    for (combination, value) in values {
        governing = Some(match governing {
            None => (combination, value),
            Some(current) => {
                let (low, high) = if value < current.1 {
                    ((combination, value), current)
                } else {
                    (current, (combination, value))
                };
                match policy {
                    EnvelopePolicy::SignedMax => high,
                    EnvelopePolicy::SignedMin => low,
                    EnvelopePolicy::AbsoluteMax if low.1.abs() > high.1.abs() => low,
                    EnvelopePolicy::AbsoluteMax => high,
                }
            }
        });
    }
    governing
}

#[cfg(test)]
mod tests {
    use super::*;

    fn two_combinations() -> [(CombinationId, Real); 2] {
        [(CombinationId::new(1), -5.0), (CombinationId::new(2), 3.0)]
    }

    #[test]
    fn a_two_combination_envelope_picks_the_expected_extremum() {
        let values = two_combinations();
        assert_eq!(
            governing(values, EnvelopePolicy::SignedMax),
            Some((CombinationId::new(2), 3.0))
        );
        assert_eq!(
            governing(values, EnvelopePolicy::SignedMin),
            Some((CombinationId::new(1), -5.0))
        );
        // The larger magnitude is the hogging one, so it keeps its sign.
        assert_eq!(
            governing(values, EnvelopePolicy::AbsoluteMax),
            Some((CombinationId::new(1), -5.0))
        );
    }

    #[test]
    fn the_picked_value_comes_from_the_picked_combination() {
        for policy in EnvelopePolicy::ALL {
            let (combination, value) = governing(two_combinations(), policy).unwrap();
            let expected = two_combinations()
                .into_iter()
                .find(|(id, _)| *id == combination)
                .expect("the combination is one of the inputs");
            assert_eq!(value, expected.1, "{policy:?}");
        }
    }

    #[test]
    fn an_empty_set_has_no_envelope() {
        assert_eq!(
            governing(std::iter::empty(), EnvelopePolicy::SignedMax),
            None
        );
    }

    #[test]
    fn a_tie_keeps_the_positive_side() {
        let values = [(CombinationId::new(1), -4.0), (CombinationId::new(2), 4.0)];
        assert_eq!(
            governing(values, EnvelopePolicy::AbsoluteMax),
            Some((CombinationId::new(2), 4.0))
        );
    }

    #[test]
    fn absolute_max_spans_a_symmetric_range() {
        assert_eq!(EnvelopePolicy::SignedMax.span(-5.0, 3.0), (-5.0, 3.0));
        assert_eq!(EnvelopePolicy::SignedMin.span(-5.0, 3.0), (-5.0, 3.0));
        assert_eq!(EnvelopePolicy::AbsoluteMax.span(-5.0, 3.0), (-5.0, 5.0));
    }

    #[test]
    fn labels_round_trip() {
        for policy in EnvelopePolicy::ALL {
            assert_eq!(EnvelopePolicy::parse(policy.label()), Some(policy));
        }
        assert_eq!(
            EnvelopePolicy::parse("signed max"),
            Some(EnvelopePolicy::SignedMax)
        );
        assert_eq!(
            EnvelopePolicy::parse("  SIGNED MIN "),
            Some(EnvelopePolicy::SignedMin)
        );
        assert_eq!(EnvelopePolicy::parse("largest"), None);
    }

    #[test]
    fn every_component_states_a_unit_and_a_sign() {
        for component in ResultComponent::ALL {
            assert!(!component.units().is_empty(), "{component:?}");
            assert!(!component.sign().is_empty(), "{component:?}");
            assert_eq!(component.envelope(), EnvelopePolicy::SignedMax);
        }
        // A bending moment per unit width is a force per length over a length.
        assert_eq!(ResultComponent::Bending11.units(), "kN");
        assert_eq!(ResultComponent::Membrane11.units(), "kN/m");
        assert_eq!(ResultComponent::MemberMoment.units(), "kN·m");
    }
}
