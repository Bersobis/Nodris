//! Second-order analysis checked against the beam-column solution.
//!
//! The P-Delta method is easy to make plausible: any amplification of the
//! linear answer looks like second-order behaviour. These tests pin it to the
//! closed form for a cantilever with an axial force, in compression and in
//! tension, where the two answers move in opposite directions.

use nodris_core::model::{
    Combination, CombinationId, ElementKind, Load, LoadCase, LoadCaseId, Material, MaterialId,
    Member, MemberId, Model, NodalLoad, Node, NodeId, Restraints, Section, SectionId, Support,
    SupportDefinition, SupportDefinitionId,
};
use nodris_core::{p_delta, Method, PDelta};

const ELEMENTS: usize = 8;
const LENGTH: f64 = 6.0;
const MODULUS: f64 = 210_000_000.0;
const INERTIA: f64 = 8.356e-5;
/// Reference transverse tip load, kN.
const TRANSVERSE: f64 = 1.0;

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

/// A cantilever along X with an axial force and a transverse tip load.
///
/// Every node but the base is held against everything except the axial
/// translation, the transverse one and its rotation. This section is far softer
/// about z than about y, so left free it buckles out of plane long before the
/// beam-column formula applies.
fn column(axial: f64) -> Model {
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
        .add_load_case(LoadCase::new(LoadCaseId::new(5), "LC"))
        .unwrap();
    model
        .add_load(Load::Nodal {
            case: LoadCaseId::new(5),
            load: NodalLoad::new(
                NodeId::new(ELEMENTS as u32 + 1),
                [-axial, 0.0, -TRANSVERSE],
                [0.0; 3],
            ),
        })
        .unwrap();
    model
        .add_combination(Combination::new(
            CombinationId::new(6),
            "ULS",
            vec![(LoadCaseId::new(5), 1.0)],
        ))
        .unwrap();
    model
}

/// Tip deflection of the linear cantilever, from `F·L³/3EI`.
fn linear_tip() -> f64 {
    TRANSVERSE * LENGTH.powi(3) / (3.0 * MODULUS * INERTIA)
}

/// Tip deflection of the second-order solve.
fn tip_deflection(model: &Model) -> f64 {
    let result = p_delta(model, CombinationId::new(6), PDelta::default())
        .expect("the axial force is below the buckling load");
    assert_eq!(result.provenance().method(), Method::PDelta);
    result.displacement()[ELEMENTS * 6 + 2].abs()
}

#[test]
fn a_compressed_column_matches_the_beam_column_formula() {
    let axial = 600.0;
    let k = (axial / (MODULUS * INERTIA)).sqrt();
    let k_l = k * LENGTH;
    let amplification = 3.0 * (k_l.tan() - k_l) / k_l.powi(3);
    let expected = linear_tip() * amplification;

    let found = tip_deflection(&column(axial));
    assert!(
        (found - expected).abs() < 0.03 * expected,
        "{found} against {expected}"
    );
    assert!(found > linear_tip(), "compression must amplify");
}

#[test]
fn tension_stiffens_the_same_column() {
    let axial: f64 = -300.0;
    let k = (axial.abs() / (MODULUS * INERTIA)).sqrt();
    let k_l = k * LENGTH;
    let reduction = 3.0 * (k_l - k_l.tanh()) / k_l.powi(3);
    let expected = linear_tip() * reduction;

    let found = tip_deflection(&column(axial));
    assert!(
        (found - expected).abs() < 0.03 * expected,
        "{found} against {expected}"
    );
    assert!(
        found < linear_tip(),
        "tension must stiffen, {found} against linear {}",
        linear_tip()
    );
}

#[test]
fn no_axial_force_leaves_the_linear_answer_alone() {
    let result = p_delta(&column(0.0), CombinationId::new(6), PDelta::default())
        .expect("a plain cantilever solves");
    assert_eq!(result.iterations(), 1);
    let found = result.displacement()[ELEMENTS * 6 + 2].abs();
    assert!(
        (found - linear_tip()).abs() < 1.0e-9 * linear_tip(),
        "{found}"
    );
}
