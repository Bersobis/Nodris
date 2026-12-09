//! Linear buckling checked against the Euler roots.
//!
//! A buckling factor is an elastic eigenvalue, so the only honest oracle is the
//! closed form for the boundary conditions the model actually has. The second
//! test is there because a single factor can come out right while the deflation
//! is wrong: without it, the first mode repeats and nothing notices.

use nodris_core::model::{
    Combination, CombinationId, ElementKind, Load, LoadCase, LoadCaseId, Material, MaterialId,
    Member, MemberId, Model, NodalLoad, Node, NodeId, Restraints, Section, SectionId, Support,
    SupportDefinition, SupportDefinitionId,
};
use nodris_core::{analyze_buckling, BucklingOptions, Method};

const ELEMENTS: usize = 8;
const LENGTH: f64 = 6.0;
const MODULUS: f64 = 210_000_000.0;
const INERTIA: f64 = 8.356e-5;
/// Reference axial load, kN.
const REFERENCE: f64 = 100.0;

fn material() -> Material {
    Material::from_mpa(MaterialId::new(1), "S355", 7850.0, MODULUS / 1000.0, 0.3)
}

fn section() -> Section {
    Section::new(
        SectionId::new(2),
        "IPE 300",
        MaterialId::new(1),
        5.38e-3,
        INERTIA,
        6.04e-6,
        2.01e-7,
        1.0e-7,
    )
}

/// A cantilever under a reference compression, held in the weak plane so the
/// factors are the strong-axis ones.
fn column() -> Model {
    let mut model = Model::new();
    model.add_material(material()).unwrap();
    model.add_section(section()).unwrap();
    for step in 0..=ELEMENTS {
        let x = LENGTH * step as f64 / ELEMENTS as f64;
        model
            .add_node(Node::new(NodeId::new(step as u32 + 1), x, 0.0, 0.0))
            .unwrap();
    }
    for step in 0..ELEMENTS {
        model
            .add_member(Member::new(
                MemberId::new(step as u32 + 10),
                NodeId::new(step as u32 + 1),
                NodeId::new(step as u32 + 2),
                SectionId::new(2),
                0.0,
                ElementKind::Frame,
            ))
            .unwrap();
    }
    model
        .add_support_definition(SupportDefinition::new(
            SupportDefinitionId::new(3),
            "FIXED",
            Restraints::fixed(),
        ))
        .unwrap();
    model
        .add_support(Support::new(NodeId::new(1), SupportDefinitionId::new(3)))
        .unwrap();
    model
        .add_support_definition(SupportDefinition::new(
            SupportDefinitionId::new(4),
            "PLANE",
            Restraints::new(false, true, false, true, false, true),
        ))
        .unwrap();
    for step in 1..=ELEMENTS {
        model
            .add_support(Support::new(
                NodeId::new(step as u32 + 1),
                SupportDefinitionId::new(4),
            ))
            .unwrap();
    }
    model.apply_supports().unwrap();

    model
        .add_load_case(LoadCase::new(LoadCaseId::new(5), "REF"))
        .unwrap();
    model
        .add_load(Load::Nodal {
            case: LoadCaseId::new(5),
            load: NodalLoad::new(
                NodeId::new(ELEMENTS as u32 + 1),
                [-REFERENCE, 0.0, 0.0],
                [0.0; 3],
            ),
        })
        .unwrap();
    model
        .add_combination(Combination::new(
            CombinationId::new(6),
            "REF",
            vec![(LoadCaseId::new(5), 1.0)],
        ))
        .unwrap();
    model
}

/// `β²·EI/(L²·P_ref)` for a fixed-free column, whose buckling roots are
/// `βL = (2n−1)π/2`.
///
/// The vibration roots are different: a cantilever vibrates at `βL = 1.8751`
/// but buckles at `π/2`.
fn euler_factor(root: f64) -> f64 {
    root * root * MODULUS * INERTIA / (LENGTH * LENGTH * REFERENCE)
}

#[test]
fn a_cantilever_factor_matches_euler() {
    let report = analyze_buckling(&column(), CombinationId::new(6), BucklingOptions::default())
        .expect("the column buckles");

    assert_eq!(report.method(), "linear buckling");
    assert_eq!(report.provenance().method(), Method::Buckling);
    assert_eq!(report.provenance().modes(), Some(1));

    let expected = euler_factor(std::f64::consts::FRAC_PI_2);
    let found = report.modes()[0].factor();
    assert!(
        (found - expected).abs() < 0.01 * expected,
        "{found} against {expected}"
    );
}

#[test]
fn the_second_factor_follows_the_second_root() {
    let report = analyze_buckling(
        &column(),
        CombinationId::new(6),
        BucklingOptions {
            modes: 2,
            ..BucklingOptions::default()
        },
    )
    .expect("two factors");

    assert_eq!(report.provenance().modes(), Some(2));
    let first = report.modes()[0].factor();
    let second = report.modes()[1].factor();
    assert!(second > first, "{first} then {second}");

    let expected = euler_factor(1.5 * std::f64::consts::PI);
    assert!(
        (second - expected).abs() < 0.05 * expected,
        "{second} against {expected}"
    );

    // The shapes are not the same mode twice: deflation did its job.
    let first_shape = report.modes()[0].shape();
    let second_shape = report.modes()[1].shape();
    let difference: f64 = first_shape
        .iter()
        .zip(second_shape)
        .map(|(a, b)| (a - b).abs())
        .sum();
    assert!(difference > 1.0e-3, "{difference}");
}
