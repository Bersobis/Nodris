//! Steel cross-section classification, resistance and member buckling,
//! EN 1993-1-1.
//!
//! A section's class decides which resistance formula applies, so it cannot be
//! an assumption hidden inside one, and a resistance without its partial factor
//! is not a result. Both live here: classification in Table 5.2 terms, and the
//! plastic resistances in clause 6.2 terms, with the factors passed in rather
//! than assumed. This module answers one question — given a
//! plate geometry, an action and a yield strength, which class is the section
//! and which element governs — and returns the slenderness it compared, so the
//! answer can be checked by hand.
//!
//! The classification works on the plate geometry, not on `model::Section`,
//! because a section record carries area and inertias and not the widths and
//! thicknesses the limits are written in. A caller that has both passes the
//! geometry here.
//!
//! Two simplifications are stated rather than hidden:
//!
//! - A rolled I or H section's outstand is measured between the root fillets,
//!   `c = (b − tw − 2r)/2` for the flange and `c = h − 2tf − 2r` for the web.
//!   Leaving the fillets out is conservative by a few percent and is what the
//!   tables in this module assume.
//! - A hollow section's flat width ignores the corner radii, which is the
//!   conservative reading of `b − 3t` and keeps the arithmetic checkable.

use crate::math::Real;

/// Yield strength the slenderness factor is referred to, in N/mm².
pub const EPSILON_REFERENCE: Real = 235.0;

/// `ε = √(235/fy)`, with `fy` in N/mm².
pub fn epsilon(yield_strength: Real) -> Real {
    (EPSILON_REFERENCE / yield_strength).sqrt()
}

/// The four classes of EN 1993-1-1 5.5.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum SectionClass {
    /// A plastic hinge can form and rotate.
    Class1,
    /// A plastic hinge can form with limited rotation.
    Class2,
    /// The elastic moment resistance is reached; no hinge.
    Class3,
    /// Local buckling prevents the elastic resistance being reached.
    Class4,
}

impl SectionClass {
    /// Every class, most favourable first.
    pub const ALL: [Self; 4] = [Self::Class1, Self::Class2, Self::Class3, Self::Class4];

    /// The class number, as printed in a report.
    pub fn number(self) -> u8 {
        match self {
            Self::Class1 => 1,
            Self::Class2 => 2,
            Self::Class3 => 3,
            Self::Class4 => 4,
        }
    }

    /// The name used in a report.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Class1 => "class 1",
            Self::Class2 => "class 2",
            Self::Class3 => "class 3",
            Self::Class4 => "class 4",
        }
    }

    /// The limit the class is measured against, from the three boundaries.
    ///
    /// Class 4 has no boundary of its own: it is what lies past the third, so
    /// that boundary is the one reported.
    fn boundary(self, limits: [Real; 3]) -> Real {
        limits[(self.number() as usize - 1).min(2)]
    }

    /// The class a slenderness reaches, given the three limits in ascending
    /// order.
    fn from_limits(slenderness: Real, limits: [Real; 3]) -> Self {
        if slenderness <= limits[0] {
            Self::Class1
        } else if slenderness <= limits[1] {
            Self::Class2
        } else if slenderness <= limits[2] {
            Self::Class3
        } else {
            Self::Class4
        }
    }
}

/// What the section is being asked to carry.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Action {
    /// Bending about the strong axis.
    Bending,
    /// Uniform compression.
    Compression,
}

/// The plate geometry a classification needs, in millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SectionShape {
    /// A rolled I or H section: depth, flange width, web and flange thickness,
    /// and root radius.
    I {
        /// Overall depth.
        h: Real,
        /// Flange width.
        b: Real,
        /// Web thickness.
        tw: Real,
        /// Flange thickness.
        tf: Real,
        /// Root radius.
        r: Real,
    },
    /// A hot-rolled rectangular hollow section: depth, width, wall thickness and
    /// corner radius.
    Rhs {
        /// Overall depth.
        h: Real,
        /// Overall width.
        b: Real,
        /// Wall thickness.
        t: Real,
        /// Corner radius.
        r: Real,
    },
    /// A circular hollow section: diameter and wall thickness.
    Chs {
        /// Outside diameter.
        d: Real,
        /// Wall thickness.
        t: Real,
    },
}

/// The class a section reaches, and the comparison that decided it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Classification {
    /// The governing class.
    pub class: SectionClass,
    /// The governing element's slenderness `c/t`.
    pub slenderness: Real,
    /// The limit for that element at the governing class boundary.
    pub limit: Real,
    /// Which element governed: `"flange"` or `"web"`.
    pub element: &'static str,
}

/// Classifies a section under one action, at a yield strength in N/mm².
///
/// The governing element is the one with the higher class; on a tie the flange
/// is reported, because that is the element a reader looks at first.
pub fn classify(shape: &SectionShape, action: Action, yield_strength: Real) -> Classification {
    let eps = epsilon(yield_strength);
    let (flange, web) = slendernesses(shape);

    // An I-section flange is an outstand; every wall of a hollow section is an
    // internal element, which is why the same ratio passes in one and fails in
    // the other.
    let (flange_element, web_element) = match shape {
        SectionShape::I { .. } => (Element::Outstand, Element::Internal),
        SectionShape::Rhs { .. } => (Element::Internal, Element::Internal),
        SectionShape::Chs { .. } => (Element::Internal, Element::Internal),
    };
    let flange_limits = limits(flange_element, action);
    let web_limits = limits(web_element, action);

    let flange_class = SectionClass::from_limits(flange, scaled(flange_limits, eps));
    let web_class = SectionClass::from_limits(web, scaled(web_limits, eps));

    // A circular hollow section has one element, and its limits are in ε².
    if let SectionShape::Chs { d, t } = shape {
        let ratio = d / t;
        let limits = [50.0 * eps * eps, 70.0 * eps * eps, 90.0 * eps * eps];
        let class = SectionClass::from_limits(ratio, limits);
        return Classification {
            class,
            slenderness: ratio,
            limit: class.boundary(limits),
            element: "wall",
        };
    }

    let (class, element) = if web_class >= flange_class {
        (web_class, "web")
    } else {
        (flange_class, "flange")
    };
    let limits = if element == "web" {
        web_limits
    } else {
        flange_limits
    };
    let slenderness = if element == "web" { web } else { flange };
    Classification {
        class,
        slenderness,
        limit: class.boundary(limits) * eps,
        element,
    }
}

/// Whether a plate is an outstand or an internal element.
///
/// The distinction decides the limits: an outstand has one free edge and a much
/// tighter limit than a plate supported on both sides.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Element {
    /// One edge free: an I-section flange.
    Outstand,
    /// Both edges supported: a web, or any wall of a hollow section.
    Internal,
}

/// Table 5.2 limits for an element under an action.
fn limits(element: Element, action: Action) -> [Real; 3] {
    match (element, action) {
        (Element::Outstand, _) => [9.0, 10.0, 14.0],
        (Element::Internal, Action::Bending) => [72.0, 83.0, 124.0],
        (Element::Internal, Action::Compression) => [33.0, 38.0, 42.0],
    }
}

/// The flange and web slendernesses `c/t` of a shape, in millimetres.
fn slendernesses(shape: &SectionShape) -> (Real, Real) {
    match *shape {
        SectionShape::I { h, b, tw, tf, r } => {
            let flange = (b - tw - 2.0 * r) / 2.0 / tf;
            let web = (h - 2.0 * tf - 2.0 * r) / tw;
            (flange, web)
        }
        SectionShape::Rhs { h, b, t, .. } => {
            // Corner radii ignored: the conservative flat width.
            (b / t, h / t)
        }
        SectionShape::Chs { d, t } => (d / t, d / t),
    }
}

fn scaled(limits: [Real; 3], eps: Real) -> [Real; 3] {
    [limits[0] * eps, limits[1] * eps, limits[2] * eps]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// IPE 300, the section the rest of the suite uses.
    fn ipe_300() -> SectionShape {
        SectionShape::I {
            h: 300.0,
            b: 150.0,
            tw: 7.1,
            tf: 10.7,
            r: 15.0,
        }
    }

    #[test]
    fn the_slenderness_factor_follows_the_yield_strength() {
        assert!((epsilon(235.0) - 1.0).abs() < 1.0e-12);
        assert!((epsilon(355.0) - 0.813_6).abs() < 1.0e-4);
        assert!((epsilon(275.0) - 0.924_5).abs() < 1.0e-4);
    }

    #[test]
    fn an_ipe_300_is_class_one_in_bending_at_s355() {
        let classification = classify(&ipe_300(), Action::Bending, 355.0);
        // Flange: (150 − 7.1 − 30)/2 / 10.7 = 5.28, limit 9ε = 7.32.
        // Web: (300 − 21.4 − 30)/7.1 = 35.0, limit 72ε = 58.6.
        assert_eq!(classification.class, SectionClass::Class1);
        assert_eq!(classification.element, "web");
        assert!(
            (classification.slenderness - 35.0).abs() < 0.1,
            "{classification:?}"
        );
        assert!(
            (classification.limit - 72.0 * epsilon(355.0)).abs() < 1.0e-9,
            "{classification:?}"
        );
    }

    #[test]
    fn the_same_ipe_300_is_class_four_in_compression_at_s355() {
        // Web: 35.0 against 33ε = 26.8, 38ε = 30.9 and 42ε = 34.2, so it is
        // past the class 3 limit. A published table that calls this class 3 is
        // measuring the flat depth between the fillets.
        let classification = classify(&ipe_300(), Action::Compression, 355.0);
        assert_eq!(classification.class, SectionClass::Class4);
        assert_eq!(classification.element, "web");
    }

    #[test]
    fn the_same_section_is_class_two_at_s275() {
        // ε rises with the lower yield strength: 38ε = 35.1 against 35.0, so
        // the web clears class 2 but not class 1 (33ε = 30.5).
        let classification = classify(&ipe_300(), Action::Compression, 275.0);
        assert_eq!(classification.class, SectionClass::Class2);
        assert_eq!(classification.element, "web");
    }

    #[test]
    fn a_hot_rolled_rhs_is_class_one_in_compression() {
        // 200 × 100 × 8 at S355: flange 100/8 = 12.5 against 33ε = 26.8,
        // web 200/8 = 25.0 against the same limit.
        let shape = SectionShape::Rhs {
            h: 200.0,
            b: 100.0,
            t: 8.0,
            r: 12.0,
        };
        let classification = classify(&shape, Action::Compression, 355.0);
        assert_eq!(classification.class, SectionClass::Class1);
        assert!((classification.slenderness - 25.0).abs() < 1.0e-12);
        assert_eq!(classification.element, "web");
    }

    #[test]
    fn a_slender_rhs_reaches_class_four() {
        // 200 × 100 × 4 at S355: flange 25.0 and web 50.0 against 42ε = 34.2.
        let shape = SectionShape::Rhs {
            h: 200.0,
            b: 100.0,
            t: 4.0,
            r: 6.0,
        };
        let classification = classify(&shape, Action::Compression, 355.0);
        assert_eq!(classification.class, SectionClass::Class4);
        assert!((classification.slenderness - 50.0).abs() < 1.0e-12);
    }

    #[test]
    fn a_circular_hollow_section_uses_the_squared_factor() {
        // 168.3 × 5 at S355: d/t = 33.66, against 50ε² = 33.1, 70ε² = 46.3.
        let shape = SectionShape::Chs { d: 168.3, t: 5.0 };
        let classification = classify(&shape, Action::Bending, 355.0);
        assert_eq!(classification.class, SectionClass::Class2);
        assert_eq!(classification.element, "wall");
        assert!((classification.slenderness - 33.66).abs() < 0.01);
    }

    #[test]
    fn the_classes_order_from_better_to_worse() {
        assert!(SectionClass::Class1 < SectionClass::Class2);
        assert!(SectionClass::Class3 < SectionClass::Class4);
        for class in SectionClass::ALL {
            assert!(!class.as_str().is_empty());
        }
        assert_eq!(SectionClass::Class3.number(), 3);
    }
}

/// Partial factors for a resistance check, EN 1993-1-1 6.1.
///
/// Passed in rather than defaulted inside a formula: a resistance without its
/// factor cannot be audited, and a national annex may change one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PartialFactors {
    /// Resistance of a cross-section, whatever the class.
    pub gamma_m0: Real,
    /// Resistance of a member against instability.
    pub gamma_m1: Real,
    /// Resistance of a joint or a bolt.
    pub gamma_m2: Real,
}

impl Default for PartialFactors {
    fn default() -> Self {
        Self {
            gamma_m0: 1.0,
            gamma_m1: 1.0,
            gamma_m2: 1.25,
        }
    }
}

/// The plastic resistances of one cross-section, in kN and kN·m.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CrossSectionResistance {
    /// Plastic axial resistance, `A·fy/γM0`.
    pub n_pl: Real,
    /// Plastic moment about the strong axis, `Wpl,y·fy/γM0`.
    pub m_pl_y: Real,
    /// Plastic moment about the weak axis, `Wpl,z·fy/γM0`.
    pub m_pl_z: Real,
    /// Plastic shear resistance, `Av·fy/(√3·γM0)`.
    pub v_pl: Real,
    /// Shear area used for `v_pl`, in mm².
    pub shear_area: Real,
    /// Plastic modulus about the strong axis, in mm³.
    pub w_pl_y: Real,
    /// Plastic modulus about the weak axis, in mm³.
    pub w_pl_z: Real,
}

/// The plastic resistances of a cross-section at a yield strength in N/mm².
///
/// `section` supplies the area, `shape` the widths the plastic modulus and the
/// shear area are built from. Everything crosses into millimetres and newtons
/// once, here, and comes back in kN and kN·m; no caller converts again.
///
/// The plastic modulus is built from the plates and ignores root fillets, which
/// is conservative by about four percent on a rolled I section.
pub fn cross_section_resistance(
    section: &crate::model::Section,
    shape: &SectionShape,
    yield_strength: Real,
    factors: PartialFactors,
) -> CrossSectionResistance {
    let area = section.area * 1.0e6;
    let (w_pl_y, w_pl_z) = plastic_modulus(shape);
    let shear_area = shear_area(shape, area);

    let n_pl = area * yield_strength / factors.gamma_m0 / 1000.0;
    let m_pl_y = w_pl_y * yield_strength / factors.gamma_m0 / 1.0e6;
    let m_pl_z = w_pl_z * yield_strength / factors.gamma_m0 / 1.0e6;
    let v_pl = shear_area * yield_strength / (3.0_f64.sqrt() * factors.gamma_m0) / 1000.0;

    CrossSectionResistance {
        n_pl,
        m_pl_y,
        m_pl_z,
        v_pl,
        shear_area,
        w_pl_y,
        w_pl_z,
    }
}

/// Plastic moduli about the two axes, in mm³.
fn plastic_modulus(shape: &SectionShape) -> (Real, Real) {
    match *shape {
        SectionShape::I { h, b, tw, tf, .. } => {
            // Two flanges plus the web between them.
            let strong = b * tf * (h - tf) + tw * (h - 2.0 * tf).powi(2) / 4.0;
            // Weak axis: each flange is a rectangle, the web is on the axis.
            let weak = 2.0 * tf * b * b / 4.0 + (h - 2.0 * tf) * tw * tw / 4.0;
            (strong, weak)
        }
        SectionShape::Rhs { h, b, t, .. } => {
            let inner_h = h - 2.0 * t;
            let inner_b = b - 2.0 * t;
            let strong = (b * h * h - inner_b * inner_h * inner_h) / 4.0;
            let weak = (h * b * b - inner_h * inner_b * inner_b) / 4.0;
            (strong, weak)
        }
        SectionShape::Chs { d, t } => {
            let inner = d - 2.0 * t;
            let plastic = (d.powi(3) - inner.powi(3)) / 6.0;
            (plastic, plastic)
        }
    }
}

/// Shear area for a load parallel to the depth, EN 1993-1-1 6.2.6.
fn shear_area(shape: &SectionShape, area: Real) -> Real {
    match *shape {
        SectionShape::I { h, b, tw, tf, r } => {
            // Webs plus the fillets, which is where the extra steel sits.
            let rolled = area - 2.0 * b * tf + (tw + 2.0 * r) * tf;
            // The clause floors it at the web alone.
            rolled.max((h - 2.0 * tf) * tw)
        }
        SectionShape::Rhs { h, b, .. } => area * h / (b + h),
        SectionShape::Chs { .. } => 2.0 * area / std::f64::consts::PI,
    }
}

#[cfg(test)]
mod resistance_tests {
    use super::*;
    use crate::model::{MaterialId, Section, SectionId};

    fn ipe_300() -> Section {
        Section::new(
            SectionId::new(1),
            "IPE 300",
            MaterialId::new(1),
            5.38e-3,
            8.356e-5,
            6.04e-6,
            2.01e-7,
            1.0e-7,
        )
    }

    fn ipe_300_shape() -> SectionShape {
        SectionShape::I {
            h: 300.0,
            b: 150.0,
            tw: 7.1,
            tf: 10.7,
            r: 15.0,
        }
    }

    #[test]
    fn an_ipe_300_matches_the_hand_calculation() {
        let resistance = cross_section_resistance(
            &ipe_300(),
            &ipe_300_shape(),
            355.0,
            PartialFactors::default(),
        );

        // Npl = 5380 mm² × 355 N/mm² = 1 909 900 N.
        assert!((resistance.n_pl - 1909.9).abs() < 0.1, "{resistance:?}");

        // Wpl,y from the plates: 150·10.7·289.3 + 7.1·278.6²/4 = 602 098 mm³,
        // so Mpl = 602 098 × 355 = 213.7 kN·m.
        assert!(
            (resistance.w_pl_y - 602_098.0).abs() < 10.0,
            "{resistance:?}"
        );
        assert!((resistance.m_pl_y - 213.74).abs() < 0.05, "{resistance:?}");

        // Av = 5380 − 2·150·10.7 + (7.1 + 30)·10.7 = 2566.7 mm²,
        // Vpl = 2566.7 × 355 / √3 = 526 kN.
        assert!(
            (resistance.shear_area - 2566.7).abs() < 0.5,
            "{resistance:?}"
        );
        assert!((resistance.v_pl - 526.1).abs() < 0.5, "{resistance:?}");
    }

    #[test]
    fn the_plate_modulus_is_conservative_against_the_published_one() {
        // The tables include the root fillets; this formula does not. IPE 300
        // has Wpl,y = 628.4 cm³, so the omission costs about four percent.
        let resistance = cross_section_resistance(
            &ipe_300(),
            &ipe_300_shape(),
            355.0,
            PartialFactors::default(),
        );
        let published = 628_400.0;
        assert!(resistance.w_pl_y < published, "{resistance:?}");
        assert!(resistance.w_pl_y > 0.94 * published, "{resistance:?}");
    }

    #[test]
    fn the_partial_factor_is_the_only_thing_between_the_two_answers() {
        let section = ipe_300();
        let shape = ipe_300_shape();
        let unity = cross_section_resistance(&section, &shape, 355.0, PartialFactors::default());
        let factored = cross_section_resistance(
            &section,
            &shape,
            355.0,
            PartialFactors {
                gamma_m0: 1.1,
                ..PartialFactors::default()
            },
        );
        assert!((unity.n_pl / factored.n_pl - 1.1).abs() < 1.0e-12);
        assert!((unity.m_pl_y / factored.m_pl_y - 1.1).abs() < 1.0e-12);
        assert!((unity.v_pl / factored.v_pl - 1.1).abs() < 1.0e-12);
    }

    #[test]
    fn a_hollow_section_uses_its_own_shear_area() {
        let section = Section::new(
            SectionId::new(2),
            "RHS 200x100x8",
            MaterialId::new(1),
            4.45e-3,
            2.0e-5,
            6.0e-6,
            3.0e-6,
            0.0,
        );
        let shape = SectionShape::Rhs {
            h: 200.0,
            b: 100.0,
            t: 8.0,
            r: 12.0,
        };
        let resistance =
            cross_section_resistance(&section, &shape, 355.0, PartialFactors::default());

        // Av = A·h/(b + h) = 4450 × 200/300 = 2966.7 mm².
        assert!(
            (resistance.shear_area - 2966.7).abs() < 0.5,
            "{resistance:?}"
        );
        // Wpl,y = (100·200² − 84·184²)/4 = (4 000 000 − 2 843 904)/4
        //       = 289 024 mm³.
        assert!(
            (resistance.w_pl_y - 289_024.0).abs() < 10.0,
            "{resistance:?}"
        );
    }

    #[test]
    fn a_circular_section_has_one_modulus() {
        let section = Section::new(
            SectionId::new(3),
            "CHS 168.3x5",
            MaterialId::new(1),
            2.57e-3,
            8.0e-6,
            8.0e-6,
            1.6e-5,
            0.0,
        );
        let shape = SectionShape::Chs { d: 168.3, t: 5.0 };
        let resistance =
            cross_section_resistance(&section, &shape, 355.0, PartialFactors::default());
        assert!((resistance.w_pl_y - resistance.w_pl_z).abs() < 1.0e-9);
        // Av = 2A/π.
        assert!(
            (resistance.shear_area - 2.0 * 2570.0 / std::f64::consts::PI).abs() < 0.5,
            "{resistance:?}"
        );
    }
}

/// A buckling curve, EN 1993-1-1 6.3.1.2.
///
/// The curve is an input, not a default: choosing it decides the imperfection
/// factor, and the same column can differ by tens of percent between curve A0
/// and curve D. Table 6.2 of the standard names the curve for a section and an
/// axis, and that choice belongs to the caller who knows whether the member is
/// hot-rolled or welded.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BucklingCurve {
    /// A0, the least imperfection.
    A0,
    /// A.
    A,
    /// B.
    B,
    /// C.
    C,
    /// D, the most imperfection.
    D,
}

impl BucklingCurve {
    /// Every curve, least imperfection first.
    pub const ALL: [Self; 5] = [Self::A0, Self::A, Self::B, Self::C, Self::D];

    /// The imperfection factor `α` for the curve.
    pub fn alpha(self) -> Real {
        match self {
            Self::A0 => 0.13,
            Self::A => 0.21,
            Self::B => 0.34,
            Self::C => 0.49,
            Self::D => 0.76,
        }
    }

    /// The name used in a report.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::A0 => "A0",
            Self::A => "A",
            Self::B => "B",
            Self::C => "C",
            Self::D => "D",
        }
    }
}

/// The bending axis a buckling check is about.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Axis {
    /// The strong axis, bending about y.
    Y,
    /// The weak axis, bending about z.
    Z,
}

impl Axis {
    /// The name used in a report.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Y => "y",
            Self::Z => "z",
        }
    }
}

/// One flexural buckling check, with every number that produced it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FlexuralCheck {
    /// The axis checked.
    pub axis: Axis,
    /// Elastic critical force, in kN.
    pub n_cr: Real,
    /// Slenderness `λ̄`.
    pub slenderness: Real,
    /// Imperfection factor of the curve used.
    pub alpha: Real,
    /// The factor `Φ`.
    pub phi: Real,
    /// The reduction factor `χ`, never above one.
    pub chi: Real,
    /// Buckling resistance `Nb,Rd`, in kN.
    pub n_b_rd: Real,
}

/// Flexural buckling resistance of a member, EN 1993-1-1 6.3.1.
///
/// `inertia` is the second moment about `axis` in m⁴, `buckling_length` the
/// effective length in m. The slenderness is referred to the yield strength, so
/// the answer is comparable with a hand calculation at the same `fy`.
pub fn flexural_check(
    section: &crate::model::Section,
    inertia: Real,
    buckling_length: Real,
    yield_strength: Real,
    axis: Axis,
    curve: BucklingCurve,
    factors: PartialFactors,
) -> FlexuralCheck {
    let area = section.area * 1.0e6;
    let n_cr = critical_force(inertia, buckling_length);
    let n_pl = area * yield_strength / 1000.0;
    let slenderness = (n_pl / n_cr).sqrt();

    let alpha = curve.alpha();
    let phi = 0.5 * (1.0 + alpha * (slenderness - 0.2) + slenderness * slenderness);
    let radicand = phi * phi - slenderness * slenderness;
    let chi = if radicand > 0.0 {
        (1.0 / (phi + radicand.sqrt())).min(1.0)
    } else {
        1.0
    };

    FlexuralCheck {
        axis,
        n_cr,
        slenderness,
        alpha,
        phi,
        chi,
        n_b_rd: chi * area * yield_strength / factors.gamma_m1 / 1000.0,
    }
}

/// Both axes, in the order a report lists them.
pub fn flexural_check_both(
    section: &crate::model::Section,
    buckling_length: Real,
    yield_strength: Real,
    curves: (BucklingCurve, BucklingCurve),
    factors: PartialFactors,
) -> (FlexuralCheck, FlexuralCheck) {
    (
        flexural_check(
            section,
            section.inertia_y,
            buckling_length,
            yield_strength,
            Axis::Y,
            curves.0,
            factors,
        ),
        flexural_check(
            section,
            section.inertia_z,
            buckling_length,
            yield_strength,
            Axis::Z,
            curves.1,
            factors,
        ),
    )
}

/// Young's modulus in N/m², the unit the Euler force comes out in.
const STEEL_MODULUS: Real = 210_000_000_000.0;

/// Euler critical force in kN, from a second moment in m⁴ and a length in m.
fn critical_force(inertia: Real, buckling_length: Real) -> Real {
    let modulus = STEEL_MODULUS;
    std::f64::consts::PI.powi(2) * modulus * inertia / (buckling_length * buckling_length) / 1000.0
}

#[cfg(test)]
mod buckling_tests {
    use super::*;
    use crate::model::{MaterialId, Section, SectionId};

    fn ipe_300() -> Section {
        Section::new(
            SectionId::new(1),
            "IPE 300",
            MaterialId::new(1),
            5.38e-3,
            8.356e-5,
            6.04e-6,
            2.01e-7,
            1.0e-7,
        )
    }

    #[test]
    fn a_pinned_column_matches_the_euler_and_en_1993_values() {
        // IPE 300, S355, 4 m about the strong axis, curve B.
        let check = flexural_check(
            &ipe_300(),
            8.356e-5,
            4.0,
            355.0,
            Axis::Y,
            BucklingCurve::B,
            PartialFactors::default(),
        );

        // Ncr = π²EI/L² = 10 824 kN.
        assert!((check.n_cr - 10_824.0).abs() < 5.0, "{check:?}");
        // λ̄ = √(A fy / Ncr) = √(1909.9/10824) = 0.420.
        assert!((check.slenderness - 0.4201).abs() < 0.001, "{check:?}");
        // χ from curve B: Φ = 0.6256, χ = 0.918.
        assert!((check.phi - 0.6256).abs() < 0.001, "{check:?}");
        assert!((check.chi - 0.9177).abs() < 0.001, "{check:?}");
        // Nb,Rd = χ Npl = 0.918 × 1909.9 = 1753 kN.
        assert!((check.n_b_rd - 1753.0).abs() < 2.0, "{check:?}");
    }

    #[test]
    fn a_stocky_column_reaches_the_plastic_resistance() {
        // A 0.5 m column: λ̄ = 0.05, below the plateau, so χ = 1.
        let check = flexural_check(
            &ipe_300(),
            8.356e-5,
            0.5,
            355.0,
            Axis::Y,
            BucklingCurve::B,
            PartialFactors::default(),
        );
        assert!(check.slenderness < 0.2, "{check:?}");
        assert!((check.chi - 1.0).abs() < 1.0e-12, "{check:?}");
        assert!((check.n_b_rd - 1909.9).abs() < 0.1, "{check:?}");
    }

    #[test]
    fn the_buckling_resistance_stays_below_the_euler_load() {
        for length in [1.0, 2.0, 4.0, 8.0] {
            let check = flexural_check(
                &ipe_300(),
                8.356e-5,
                length,
                355.0,
                Axis::Y,
                BucklingCurve::B,
                PartialFactors::default(),
            );
            assert!(check.n_b_rd < check.n_cr, "{length}: {check:?}");
            assert!(check.n_b_rd <= 1909.9 + 1.0e-9, "{length}: {check:?}");
        }
    }

    #[test]
    fn the_curve_choice_changes_the_answer() {
        // At 8 m the slenderness is 0.84, where the curves have separated: the
        // same column is 1.5 times stronger on A0 than on D.
        let a0 = flexural_check(
            &ipe_300(),
            8.356e-5,
            8.0,
            355.0,
            Axis::Y,
            BucklingCurve::A0,
            PartialFactors::default(),
        );
        let d = flexural_check(
            &ipe_300(),
            8.356e-5,
            8.0,
            355.0,
            Axis::Y,
            BucklingCurve::D,
            PartialFactors::default(),
        );
        assert!(a0.chi > d.chi, "{a0:?} {d:?}");
        // The difference is what a hardcoded curve would hide: several tens of
        // percent on the resistance.
        assert!(
            a0.n_b_rd / d.n_b_rd > 1.2,
            "{:?} against {:?}",
            a0.n_b_rd,
            d.n_b_rd
        );
    }

    #[test]
    fn the_weak_axis_buckles_first() {
        let (strong, weak) = flexural_check_both(
            &ipe_300(),
            4.0,
            355.0,
            (BucklingCurve::B, BucklingCurve::C),
            PartialFactors::default(),
        );
        assert_eq!(strong.axis, Axis::Y);
        assert_eq!(weak.axis, Axis::Z);
        assert!(weak.n_cr < strong.n_cr);
        assert!(weak.n_b_rd < strong.n_b_rd);
    }

    #[test]
    fn the_partial_factor_applies_to_the_resistance_only() {
        let unity = flexural_check(
            &ipe_300(),
            8.356e-5,
            4.0,
            355.0,
            Axis::Y,
            BucklingCurve::B,
            PartialFactors::default(),
        );
        let factored = flexural_check(
            &ipe_300(),
            8.356e-5,
            4.0,
            355.0,
            Axis::Y,
            BucklingCurve::B,
            PartialFactors {
                gamma_m1: 1.1,
                ..PartialFactors::default()
            },
        );
        assert_eq!(unity.n_cr, factored.n_cr);
        assert_eq!(unity.chi, factored.chi);
        assert!((unity.n_b_rd / factored.n_b_rd - 1.1).abs() < 1.0e-12);
    }

    #[test]
    fn the_curves_are_ordered_by_imperfection() {
        let alphas: Vec<Real> = BucklingCurve::ALL.iter().map(|c| c.alpha()).collect();
        assert!(alphas.windows(2).all(|pair| pair[0] < pair[1]));
        assert!(!BucklingCurve::A0.as_str().is_empty());
        assert_eq!(Axis::Z.as_str(), "z");
    }
}

/// Why a lateral-torsional check could not be made.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LtbError {
    /// The section carries no warping constant, so `Mcr` would be a number
    /// invented from zero.
    MissingWarpingConstant,
    /// The section carries no torsional constant, which `Mcr` needs in the same
    /// way.
    MissingTorsionConstant,
    /// The unbraced length is not positive.
    ZeroLength,
}

impl std::fmt::Display for LtbError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::MissingWarpingConstant => write!(
                f,
                "the section has no warping constant, so lateral-torsional buckling cannot be checked"
            ),
            Self::MissingTorsionConstant => write!(
                f,
                "the section has no torsional constant, so lateral-torsional buckling cannot be checked"
            ),
            Self::ZeroLength => write!(f, "the unbraced length must be positive"),
        }
    }
}

impl std::error::Error for LtbError {}

/// Shear modulus from a Poisson ratio, in N/m².
///
/// `G` is what the warping term needs, so it is an argument rather than a
/// constant: a different Poisson ratio moves it by a few percent and the caller
/// should be able to say so.
pub fn shear_modulus(poisson: Real) -> Real {
    STEEL_MODULUS / (2.0 * (1.0 + poisson))
}

/// One lateral-torsional check, with every number that produced it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LtbCheck {
    /// Elastic critical moment for the uniform-moment case, in kN·m.
    pub m_cr: Real,
    /// Slenderness `λ̄_LT`.
    pub slenderness: Real,
    /// Imperfection factor of the curve used.
    pub alpha: Real,
    /// The factor `Φ_LT`.
    pub phi: Real,
    /// The reduction factor `χ_LT`, never above one.
    pub chi: Real,
    /// Buckling resistance `Mb,Rd`, in kN·m.
    pub m_b_rd: Real,
}

/// Elastic critical moment of a doubly symmetric I-section under uniform
/// moment, EN 1993-1-1 6.3.2.2.
///
/// `Mcr = π²EIz/L² · √(Iw/Iz + L²GIt/(π²EIz))`, for a beam on fork supports
/// with its ends free to warp and its compression flange unrestrained. A
/// section without a warping or a torsional constant is refused: the formula
/// would return a number built on zero and look entirely plausible.
pub fn mcr_uniform_moment(
    section: &crate::model::Section,
    unbraced_length: Real,
    shear: Real,
) -> Result<Real, LtbError> {
    if section.warping_constant <= 0.0 {
        return Err(LtbError::MissingWarpingConstant);
    }
    if section.torsion_constant <= 0.0 {
        return Err(LtbError::MissingTorsionConstant);
    }
    if unbraced_length.is_nan() || unbraced_length <= 0.0 {
        return Err(LtbError::ZeroLength);
    }

    let bending = STEEL_MODULUS * section.inertia_z;
    let length_squared = unbraced_length * unbraced_length;
    let warping = section.warping_constant / section.inertia_z;
    let torsion = length_squared * shear * section.torsion_constant
        / (std::f64::consts::PI.powi(2) * bending);

    Ok(
        std::f64::consts::PI.powi(2) * bending / length_squared * (warping + torsion).sqrt()
            / 1000.0,
    )
}

/// Lateral-torsional buckling resistance, EN 1993-1-1 6.3.2.3.
///
/// The curve is an argument for the same reason it is in a flexural check: the
/// standard's Table 6.4 picks it from the section's proportions, and a reader
/// has to be able to see which one was used.
pub fn ltb_check(
    section: &crate::model::Section,
    shape: &SectionShape,
    yield_strength: Real,
    unbraced_length: Real,
    shear: Real,
    curve: BucklingCurve,
    factors: PartialFactors,
) -> Result<LtbCheck, LtbError> {
    let m_cr = mcr_uniform_moment(section, unbraced_length, shear)?;
    let (w_pl_y, _) = plastic_modulus(shape);
    let m_pl = w_pl_y * yield_strength / 1.0e6;
    let slenderness = (m_pl / m_cr).sqrt();

    let alpha = curve.alpha();
    // Rolled sections use a plateau at 0.4 rather than 0.2 (6.3.2.3).
    let plateau = 0.4;
    let phi = 0.5 * (1.0 + alpha * (slenderness - plateau) + slenderness * slenderness);
    let radicand = phi * phi - slenderness * slenderness;
    let chi = if radicand > 0.0 {
        (1.0 / (phi + radicand.sqrt())).min(1.0)
    } else {
        1.0
    };

    Ok(LtbCheck {
        m_cr,
        slenderness,
        alpha,
        phi,
        chi,
        m_b_rd: chi * m_pl / factors.gamma_m1,
    })
}

#[cfg(test)]
mod ltb_tests {
    use super::*;
    use crate::model::{MaterialId, Section, SectionId};

    /// IPE 300, the section used throughout the suite.
    fn ipe_300() -> Section {
        Section::new(
            SectionId::new(1),
            "IPE 300",
            MaterialId::new(1),
            5.38e-3,
            8.356e-5,
            6.04e-6,
            2.01e-7,
            1.0e-7,
        )
    }

    fn ipe_300_shape() -> SectionShape {
        SectionShape::I {
            h: 300.0,
            b: 150.0,
            tw: 7.1,
            tf: 10.7,
            r: 15.0,
        }
    }

    #[test]
    fn an_unrestrained_ipe_300_matches_the_published_check() {
        // 6 m unbraced, S355, curve B, Poisson 0.3.
        let check = ltb_check(
            &ipe_300(),
            &ipe_300_shape(),
            355.0,
            6.0,
            shear_modulus(0.3),
            BucklingCurve::B,
            PartialFactors::default(),
        )
        .expect("the section carries both constants");

        // Mcr = π²EIz/L² · √(Iw/Iz + L²GIt/(π²EIz)) = 87.4 kN·m.
        assert!((check.m_cr - 87.45).abs() < 0.2, "{check:?}");
        // λ̄_LT = √(Mpl/Mcr) = √(213.7/87.45) = 1.56.
        assert!((check.slenderness - 1.563).abs() < 0.005, "{check:?}");
        // χ_LT from curve B with the 0.4 plateau: 0.330.
        assert!((check.chi - 0.3297).abs() < 0.002, "{check:?}");
        // Mb,Rd = χ_LT Mpl = 0.330 × 213.7 = 70.5 kN·m.
        assert!((check.m_b_rd - 70.5).abs() < 0.4, "{check:?}");
    }

    #[test]
    fn a_short_beam_reaches_the_plastic_moment() {
        // Half a metre between restraints: λ̄_LT is below the plateau, so χ = 1.
        let check = ltb_check(
            &ipe_300(),
            &ipe_300_shape(),
            355.0,
            0.5,
            shear_modulus(0.3),
            BucklingCurve::B,
            PartialFactors::default(),
        )
        .expect("the section carries both constants");
        assert!(check.slenderness < 0.4, "{check:?}");
        assert!((check.chi - 1.0).abs() < 1.0e-12, "{check:?}");
        assert!((check.m_b_rd - 213.7).abs() < 0.1, "{check:?}");
    }

    #[test]
    fn the_critical_moment_grows_with_the_warping_constant() {
        let mut with_warping = ipe_300();
        with_warping.warping_constant = 2.0e-7;
        let plain = mcr_uniform_moment(&ipe_300(), 6.0, shear_modulus(0.3)).unwrap();
        let doubled = mcr_uniform_moment(&with_warping, 6.0, shear_modulus(0.3)).unwrap();
        assert!(doubled > plain, "{doubled} against {plain}");
    }

    #[test]
    fn a_missing_warping_constant_is_refused() {
        let mut section = ipe_300();
        section.warping_constant = 0.0;
        assert_eq!(
            mcr_uniform_moment(&section, 6.0, shear_modulus(0.3)).err(),
            Some(LtbError::MissingWarpingConstant)
        );
        assert_eq!(
            ltb_check(
                &section,
                &ipe_300_shape(),
                355.0,
                6.0,
                shear_modulus(0.3),
                BucklingCurve::B,
                PartialFactors::default(),
            )
            .err(),
            Some(LtbError::MissingWarpingConstant)
        );
    }

    #[test]
    fn a_missing_torsion_constant_is_refused() {
        let mut section = ipe_300();
        section.torsion_constant = 0.0;
        assert_eq!(
            mcr_uniform_moment(&section, 6.0, shear_modulus(0.3)).err(),
            Some(LtbError::MissingTorsionConstant)
        );
    }

    #[test]
    fn a_zero_length_is_refused() {
        assert_eq!(
            mcr_uniform_moment(&ipe_300(), 0.0, shear_modulus(0.3)).err(),
            Some(LtbError::ZeroLength)
        );
    }

    #[test]
    fn the_check_stays_below_the_plastic_moment() {
        let (w_pl_y, _) = plastic_modulus(&ipe_300_shape());
        let m_pl = w_pl_y * 355.0 / 1.0e6;
        for length in [1.0, 3.0, 6.0, 12.0] {
            let check = ltb_check(
                &ipe_300(),
                &ipe_300_shape(),
                355.0,
                length,
                shear_modulus(0.3),
                BucklingCurve::B,
                PartialFactors::default(),
            )
            .expect("the section carries both constants");
            assert!(check.m_b_rd <= m_pl + 1.0e-9, "{length}: {check:?}");
            assert!(check.chi <= 1.0, "{length}: {check:?}");
        }
    }
}

/// The shape of a member's bending moment between its restraints.
///
/// The diagram sets `Cm`, the equivalent uniform moment factor. It is an input
/// rather than a default because it is the difference between a check at 0.95
/// and one at 1.0, and a reader has to see which diagram was assumed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MomentDiagram {
    /// A constant moment along the member.
    Uniform,
    /// A parabolic diagram, as a uniformly distributed load produces.
    Parabolic,
    /// A triangular diagram, zero at one end.
    Triangular,
}

impl MomentDiagram {
    /// Every diagram, in the order a picker should list them.
    pub const ALL: [Self; 3] = [Self::Uniform, Self::Parabolic, Self::Triangular];

    /// The equivalent uniform moment factor `Cm`, EN 1993-1-1 Table B.3.
    pub fn cm(self) -> Real {
        match self {
            Self::Uniform => 1.0,
            Self::Parabolic => 0.95,
            Self::Triangular => 0.90,
        }
    }

    /// The name used in a report.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Uniform => "uniform",
            Self::Parabolic => "parabolic",
            Self::Triangular => "triangular",
        }
    }
}

/// Everything a 6.3.3 interaction check needs.
///
/// Written out rather than defaulted: a beam-column check that hides a
/// slenderness or a `Cm` is the kind of result that reads as an answer and is
/// not one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InteractionInput {
    /// Design axial force, compression positive, in kN.
    pub n_ed: Real,
    /// Design moment about the strong axis, in kN·m.
    pub m_y_ed: Real,
    /// Design moment about the weak axis, in kN·m.
    pub m_z_ed: Real,
    /// Plastic axial resistance, in kN.
    pub n_pl: Real,
    /// Plastic moment about the strong axis, in kN·m.
    pub m_pl_y: Real,
    /// Plastic moment about the weak axis, in kN·m.
    pub m_pl_z: Real,
    /// Reduction factor for flexural buckling about y.
    pub chi_y: Real,
    /// Reduction factor for flexural buckling about z.
    pub chi_z: Real,
    /// Reduction factor for lateral-torsional buckling, one when restrained.
    pub chi_lt: Real,
    /// Slenderness about the strong axis.
    pub slenderness_y: Real,
    /// Equivalent uniform moment factor about y.
    pub cm_y: Real,
    /// Equivalent uniform moment factor about z.
    pub cm_z: Real,
    /// Partial factors for the resistance.
    pub factors: PartialFactors,
}

/// The two interaction expressions of 6.3.3(4), and which one governs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InteractionCheck {
    /// Utilisation of expression 6.61, buckling about the strong axis.
    pub utilisation_y: Real,
    /// Utilisation of expression 6.62, buckling about the weak axis.
    pub utilisation_z: Real,
    /// The interaction factor `kyy`.
    pub k_yy: Real,
    /// The interaction factor `kzy`.
    pub k_zy: Real,
    /// The axis whose expression governs.
    pub governing: Axis,
}

impl InteractionCheck {
    /// The larger of the two utilisations.
    pub fn utilisation(&self) -> Real {
        self.utilisation_y.max(self.utilisation_z)
    }

    /// True when both expressions are satisfied.
    pub fn passes(&self) -> bool {
        self.utilisation() <= 1.0
    }
}

/// Axial plus bending interaction, EN 1993-1-1 6.3.3(4).
///
/// Uses the simplified interaction factors of Table B.1 for a rolled I section
/// of class 1 or 2, which is what the expression below states:
///
/// ```text
/// kyy = Cmy (1 + 0.6 λ̄y n_y)   capped at   Cmy (1 + 0.6 n_y)
/// kzy = 0.8 kyy
/// n_y = NEd / (χy Npl/γM1)     m_y = My,Ed / (χLT Mpl,y/γM1)
/// ```
///
/// The check exists because each half can pass on its own: a column at 0.6 of
/// its buckling resistance and a moment at 0.6 of its plastic moment is not at
/// 0.6 of anything.
pub fn interaction_check(input: &InteractionInput) -> InteractionCheck {
    let gamma = input.factors.gamma_m1;
    let n_y = input.n_ed / (input.chi_y * input.n_pl / gamma);
    let n_z = input.n_ed / (input.chi_z * input.n_pl / gamma);
    let m_y = input.m_y_ed / (input.chi_lt * input.m_pl_y / gamma);
    let m_z = input.m_z_ed / (input.chi_lt * input.m_pl_z / gamma);

    let k_yy = {
        let with_slenderness = input.cm_y * (1.0 + 0.6 * input.slenderness_y * n_y);
        let ceiling = input.cm_y * (1.0 + 0.6 * n_y);
        with_slenderness.min(ceiling)
    };
    let k_zy = 0.8 * k_yy;
    let k_zz = input.cm_z * (1.0 + 0.6 * input.slenderness_y * n_z);

    let utilisation_y = n_y + k_yy * m_y + k_zy * m_z;
    let utilisation_z = n_z + k_zy * m_y + k_zz * m_z;

    InteractionCheck {
        utilisation_y,
        utilisation_z,
        k_yy,
        k_zy,
        governing: if utilisation_y >= utilisation_z {
            Axis::Y
        } else {
            Axis::Z
        },
    }
}

#[cfg(test)]
mod interaction_tests {
    use super::*;

    /// A beam-column on the IPE 300 of the rest of the suite, at S355.
    fn beam_column() -> InteractionInput {
        InteractionInput {
            n_ed: 500.0,
            m_y_ed: 80.0,
            m_z_ed: 0.0,
            n_pl: 1909.9,
            m_pl_y: 213.74,
            m_pl_z: 62.28,
            chi_y: 0.918,
            chi_z: 0.5,
            chi_lt: 1.0,
            slenderness_y: 0.4201,
            cm_y: MomentDiagram::Parabolic.cm(),
            cm_z: MomentDiagram::Uniform.cm(),
            factors: PartialFactors::default(),
        }
    }

    #[test]
    fn a_beam_column_matches_the_worked_example() {
        let check = interaction_check(&beam_column());

        // n_y = 500/(0.918·1909.9) = 0.2852
        // kyy = 0.95(1 + 0.6·0.4201·0.2852) = 1.0183
        // m_y = 80/213.74 = 0.3743
        // 6.61: 0.2852 + 1.0183·0.3743 = 0.6664
        assert!((check.k_yy - 1.0183).abs() < 0.001, "{check:?}");
        assert!((check.utilisation_y - 0.6664).abs() < 0.002, "{check:?}");

        // kzy = 0.8 kyy = 0.8146; n_z = 500/(0.5·1909.9) = 0.5236
        // 6.62: 0.5236 + 0.8146·0.3743 = 0.8285
        assert!((check.k_zy - 0.8146).abs() < 0.001, "{check:?}");
        assert!((check.utilisation_z - 0.8285).abs() < 0.002, "{check:?}");

        assert_eq!(check.governing, Axis::Z);
        assert!(check.passes());
    }

    #[test]
    fn each_half_can_pass_while_the_pair_does_not() {
        let mut input = beam_column();
        // Each utilisation alone is below one: 0.55 of the buckling
        // resistance and 0.9 of the plastic moment.
        input.n_ed = 0.55 * input.chi_y * input.n_pl;
        input.m_y_ed = 0.9 * input.m_pl_y;
        let check = interaction_check(&input);

        let n_ratio = input.n_ed / (input.chi_y * input.n_pl);
        let m_ratio = input.m_y_ed / input.m_pl_y;
        assert!(n_ratio < 1.0 && m_ratio < 1.0, "{n_ratio} {m_ratio}");
        assert!(!check.passes(), "{check:?}");
    }

    #[test]
    fn the_cm_factor_is_the_callers_to_choose() {
        let mut uniform = beam_column();
        uniform.cm_y = MomentDiagram::Uniform.cm();
        let mut parabolic = beam_column();
        parabolic.cm_y = MomentDiagram::Parabolic.cm();

        let uniform_check = interaction_check(&uniform);
        let parabolic_check = interaction_check(&parabolic);
        assert!(uniform_check.k_yy > parabolic_check.k_yy);
        assert!(uniform_check.utilisation() > parabolic_check.utilisation());
    }

    #[test]
    fn the_slenderness_term_is_capped_at_one() {
        // A very stocky column with a large slenderness ratio: the cap keeps
        // kyy from growing without bound.
        let mut input = beam_column();
        input.slenderness_y = 10.0;
        input.n_ed = 0.5 * input.chi_y * input.n_pl;
        let check = interaction_check(&input);

        let n_y = 0.5;
        let ceiling = input.cm_y * (1.0 + 0.6 * n_y);
        assert!((check.k_yy - ceiling).abs() < 1.0e-12, "{check:?}");
    }

    #[test]
    fn an_axial_only_member_reduces_to_the_buckling_check() {
        let mut input = beam_column();
        input.m_y_ed = 0.0;
        input.m_z_ed = 0.0;
        let check = interaction_check(&input);

        // With no moment the utilisation is the axial ratio alone.
        assert!(
            (check.utilisation_y - input.n_ed / (input.chi_y * input.n_pl)).abs() < 1.0e-12,
            "{check:?}"
        );
        assert!(check.utilisation_z > check.utilisation_y);
    }

    #[test]
    fn every_diagram_has_a_name_and_a_factor() {
        for diagram in MomentDiagram::ALL {
            assert!(!diagram.as_str().is_empty());
            assert!(diagram.cm() > 0.0 && diagram.cm() <= 1.0);
        }
        assert_eq!(MomentDiagram::Uniform.cm(), 1.0);
    }
}
