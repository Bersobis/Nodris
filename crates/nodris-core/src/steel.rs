//! Steel cross-section classification and resistance, EN 1993-1-1.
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
