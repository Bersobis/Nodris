//! The rolled-section catalogue: named sections that resolve to one shape.
//!
//! A design check needs a section by name, and the name has to mean the same
//! shape every time — in an example, in a test and in a document. Keeping the
//! data here rather than inline at each call site is what makes `IPE 300` a
//! fact instead of a habit.
//!
//! The data and the formulas are separate on purpose. A rolled I section's
//! properties come from the mill's table and are quoted; a hollow section's are
//! computed from its dimensions by [`hollow_properties`], because the closed
//! forms are exact and a table would only add transcription risk. The
//! difference is stated per family rather than hidden behind one accessor.

use crate::math::Real;
use crate::steel::SectionShape;

/// The family a section belongs to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Family {
    /// A parallel-flange I section.
    Ipe,
    /// A wide-flange I section, light series.
    Hea,
    /// A wide-flange I section, normal series.
    Heb,
    /// A wide-flange I section, heavy series.
    Hem,
    /// A hot-rolled rectangular hollow section.
    Rhs,
    /// A hot-rolled circular hollow section.
    Chs,
}

impl Family {
    /// The name used in a report.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Ipe => "IPE",
            Self::Hea => "HEA",
            Self::Heb => "HEB",
            Self::Hem => "HEM",
            Self::Rhs => "RHS",
            Self::Chs => "CHS",
        }
    }
}

/// One catalogue entry.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CataloguedSection {
    /// The designation, exactly as a document would name it.
    pub name: &'static str,
    /// The family the designation belongs to.
    pub family: Family,
    /// Plate geometry, for classification and plastic properties.
    pub shape: SectionShape,
    /// Area in m².
    pub area: Real,
    /// Second moment about the strong axis, in m⁴.
    pub inertia_y: Real,
    /// Second moment about the weak axis, in m⁴.
    pub inertia_z: Real,
    /// Torsional constant, in m⁴.
    pub torsion_constant: Real,
    /// Warping constant, in m⁶.
    pub warping_constant: Real,
}

/// Published properties of a rolled I section, from the mill's table.
///
/// Areas in cm², second moments and the torsional constant in cm⁴, the warping
/// constant in 10³ cm⁶; the conversion happens once, here.
#[allow(clippy::too_many_arguments)]
const fn i_section(
    name: &'static str,
    family: Family,
    h: Real,
    b: Real,
    tw: Real,
    tf: Real,
    r: Real,
    area_cm2: Real,
    inertia_y_cm4: Real,
    inertia_z_cm4: Real,
    torsion_cm4: Real,
    warping_1e3_cm6: Real,
) -> CataloguedSection {
    CataloguedSection {
        name,
        family,
        shape: SectionShape::I { h, b, tw, tf, r },
        // 1 cm² = 1e-4 m², 1 cm⁴ = 1e-8 m⁴, 1e3 cm⁶ = 1e-9 m⁶.
        area: area_cm2 * 1.0e-4,
        inertia_y: inertia_y_cm4 * 1.0e-8,
        inertia_z: inertia_z_cm4 * 1.0e-8,
        torsion_constant: torsion_cm4 * 1.0e-8,
        warping_constant: warping_1e3_cm6 * 1.0e-9,
    }
}

/// The catalogue. Names are unique and matched exactly.
pub const CATALOGUE: &[CataloguedSection] = &[
    i_section(
        "IPE 200",
        Family::Ipe,
        200.0,
        100.0,
        5.6,
        8.5,
        12.0,
        28.5,
        1943.0,
        142.4,
        6.98,
        13.0,
    ),
    i_section(
        "IPE 300",
        Family::Ipe,
        300.0,
        150.0,
        7.1,
        10.7,
        15.0,
        53.8,
        8356.0,
        604.0,
        20.1,
        87.9,
    ),
    i_section(
        "HEA 200",
        Family::Hea,
        190.0,
        200.0,
        6.5,
        10.0,
        18.0,
        53.8,
        3692.0,
        1336.0,
        21.5,
        108.0,
    ),
    i_section(
        "HEB 200",
        Family::Heb,
        200.0,
        200.0,
        9.0,
        15.0,
        18.0,
        78.1,
        5696.0,
        2003.0,
        59.3,
        171.0,
    ),
    // Hollow sections are built from their dimensions rather than quoted.
    hollow("RHS 200x100x8", Family::Rhs, 200.0, 100.0, 8.0, 12.0),
    hollow("CHS 168.3x5", Family::Chs, 168.3, 168.3, 5.0, 0.0),
];

/// The properties of a hollow section, from its dimensions.
///
/// Exact for a rectangular or circular tube with sharp corners; a hot-rolled
/// section has rounded corners, which makes these a fraction conservative. The
/// circular case uses the annulus formulas, so the rectangular branch is not
/// reached with `b = d`.
pub fn hollow_properties(shape: SectionShape) -> (Real, Real, Real, Real) {
    // Returns (area, Iy, Iz, J) in m² and m⁴.
    match shape {
        SectionShape::Rhs { h, b, t, .. } => {
            let inner_h = h - 2.0 * t;
            let inner_b = b - 2.0 * t;
            let area = (b * h - inner_b * inner_h) * 1.0e-6;
            let inertia_y = (b * h.powi(3) - inner_b * inner_h.powi(3)) / 12.0 * 1.0e-12;
            let inertia_z = (h * b.powi(3) - inner_h * inner_b.powi(3)) / 12.0 * 1.0e-12;
            // A thin-walled closed rectangle: J from the enclosed area and the
            // perimeter, as in EN 1993-1-1 6.2.6 or any torsion text.
            let enclosed = inner_b * inner_h;
            let perimeter = 2.0 * (inner_b + inner_h);
            let torsion = 4.0 * enclosed * enclosed / perimeter * t * 1.0e-12;
            (area, inertia_y, inertia_z, torsion)
        }
        SectionShape::Chs { d, t } => {
            let inner = d - 2.0 * t;
            let area = std::f64::consts::PI / 4.0 * (d * d - inner * inner) * 1.0e-6;
            let inertia = std::f64::consts::PI / 64.0 * (d.powi(4) - inner.powi(4)) * 1.0e-12;
            (area, inertia, inertia, 2.0 * inertia)
        }
        SectionShape::I { .. } => (0.0, 0.0, 0.0, 0.0),
    }
}

/// A hollow entry, with its properties computed from the dimensions.
const fn hollow(
    name: &'static str,
    family: Family,
    h: Real,
    b: Real,
    t: Real,
    r: Real,
) -> CataloguedSection {
    // `const fn` cannot call `hollow_properties`, so the entry carries a flag in
    // its name and the properties are filled by `lookup`. This keeps the table
    // a table.
    let _ = r;
    CataloguedSection {
        name,
        family,
        shape: if matches!(family, Family::Chs) {
            SectionShape::Chs { d: h, t }
        } else {
            SectionShape::Rhs { h, b, t, r }
        },
        area: 0.0,
        inertia_y: 0.0,
        inertia_z: 0.0,
        torsion_constant: 0.0,
        warping_constant: 0.0,
    }
}

/// Looks a section up by its designation.
///
/// Returns `None` rather than a guess: a misspelt name in a document is a
/// mistake to report, not a section to invent.
pub fn lookup(name: &str) -> Option<CataloguedSection> {
    let entry = CATALOGUE.iter().find(|entry| entry.name == name)?;
    let mut resolved = *entry;
    if matches!(resolved.family, Family::Rhs | Family::Chs) {
        let (area, inertia_y, inertia_z, torsion) = hollow_properties(resolved.shape);
        resolved.area = area;
        resolved.inertia_y = inertia_y;
        resolved.inertia_z = inertia_z;
        resolved.torsion_constant = torsion;
        // An open section warps; a closed one barely does, and EN 1993-1-1
        // ignores it for a hollow section.
        resolved.warping_constant = 0.0;
    }
    Some(resolved)
}

/// Every designation, in catalogue order.
pub fn names() -> impl Iterator<Item = &'static str> {
    CATALOGUE.iter().map(|entry| entry.name)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_lookup_returns_the_published_properties() {
        let section = lookup("IPE 300").expect("a catalogued section");
        assert_eq!(section.family, Family::Ipe);
        assert!((section.area - 5.38e-3).abs() < 1.0e-9, "{section:?}");
        assert!(
            (section.inertia_y - 8.356e-5).abs() < 1.0e-12,
            "{section:?}"
        );
        assert!((section.inertia_z - 6.04e-6).abs() < 1.0e-12, "{section:?}");
        assert!((section.torsion_constant - 2.01e-7).abs() < 1.0e-12);
        assert!((section.warping_constant - 8.79e-8).abs() < 1.0e-12);
        assert_eq!(
            section.shape,
            SectionShape::I {
                h: 300.0,
                b: 150.0,
                tw: 7.1,
                tf: 10.7,
                r: 15.0,
            }
        );
    }

    #[test]
    fn a_hollow_section_gets_its_properties_from_its_dimensions() {
        let section = lookup("CHS 168.3x5").expect("a catalogued section");
        // di = 158.3, so A = π/4 (168.3² − 158.3²) = π/4 · 3266 = 2565 mm².
        assert!((section.area - 2.5651e-3).abs() < 1.0e-7, "{section:?}");
        // I = π/64 (168.3⁴ − 158.3⁴) = π/64 · 1.7435e8 = 8.558e6 mm⁴.
        assert!((section.inertia_y - 8.558e-6).abs() < 1.0e-8, "{section:?}");
        assert!((section.inertia_z - section.inertia_y).abs() < 1.0e-15);
        // J = 2I for a thin tube.
        assert!((section.torsion_constant - 2.0 * section.inertia_y).abs() < 1.0e-15);
        assert_eq!(section.warping_constant, 0.0);
    }

    #[test]
    fn a_rectangular_hollow_section_has_its_own_weak_axis() {
        let section = lookup("RHS 200x100x8").expect("a catalogued section");
        assert!(section.inertia_y > section.inertia_z, "{section:?}");
        // A = 100·200 − 84·184 = 4544 mm².
        assert!((section.area - 4.544e-3).abs() < 1.0e-9, "{section:?}");
        assert!(section.torsion_constant > 0.0);
    }

    #[test]
    fn an_unknown_name_is_a_miss_not_a_guess() {
        assert!(lookup("IPE 301").is_none());
        assert!(lookup("ipe 300").is_none());
        assert!(lookup("").is_none());
    }

    #[test]
    fn the_catalogue_has_unique_names() {
        let mut seen: Vec<&str> = Vec::new();
        for name in names() {
            assert!(!seen.contains(&name), "{name} appears twice");
            seen.push(name);
        }
        assert_eq!(seen.len(), CATALOGUE.len());
        assert!(seen.contains(&"IPE 300"));
    }

    #[test]
    fn every_family_has_a_name() {
        for family in [
            Family::Ipe,
            Family::Hea,
            Family::Heb,
            Family::Hem,
            Family::Rhs,
            Family::Chs,
        ] {
            assert!(!family.as_str().is_empty());
        }
    }
}
