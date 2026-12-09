//! Every load type has to balance at the supports.
//!
//! The sum of the reactions is the cheapest global check that a load path is
//! complete: if a member load never reached its element, or an area pressure
//! missed a face, the total comes out short and nothing else notices. Each test
//! compares the reactions with the load the model was given, not with the
//! right-hand side it produced, so an equivalent load that is internally
//! consistent but wrong still fails.

use nodris_core::model::{
    Area, AreaId, AreaKind, Combination, CombinationId, ElementKind, Load, LoadCase, LoadCaseId,
    Material, MaterialId, Member, MemberId, Model, NodalLoad, Node, NodeId, PatchId, Restraints,
    Section, SectionId, SplinePatch, Support, SupportDefinition, SupportDefinitionId,
};
use nodris_core::{assemble_stiffness, reactions, solve, ElementSet, LoadPlan};

const DOF_PER_NODE: usize = 6;
const DENSITY: f64 = 7850.0;
const THICKNESS: f64 = 0.02;

fn material() -> Material {
    Material::from_mpa(MaterialId::new(1), "S355", DENSITY, 210_000.0, 0.3)
}

fn section() -> Section {
    Section::new(
        SectionId::new(2),
        "IPE 300",
        MaterialId::new(1),
        5.38e-3,
        8.356e-5,
        6.04e-6,
        2.01e-7,
        1.0e-7,
    )
}

/// A solved model, with the load it was solved for and what the supports took.
struct Solved {
    set: ElementSet,
    reaction: Vec<f64>,
}

impl Solved {
    fn reaction_sum(&self, component: usize) -> f64 {
        (0..self.set.node_count())
            .map(|node| self.reaction[node * DOF_PER_NODE + component])
            .sum()
    }
}

fn solve_model(model: &Model, combination: CombinationId) -> Solved {
    let mut set = ElementSet::build(model).expect("a valid model");
    set.apply_supports(model);
    let plan = LoadPlan::build(model, combination).expect("a valid combination");
    let load = plan
        .right_hand_side(model, &set)
        .expect("the load reaches the equations");
    let displacement = solve(&set, assemble_stiffness(&set), &load).expect("the model is solvable");
    let reaction = reactions(&set, &displacement, &load).expect("matching vectors");
    Solved { set, reaction }
}

/// Adds one load case with one load and a combination that factors it once.
fn with_load(mut model: Model, case: LoadCaseId, combination: CombinationId, load: Load) -> Model {
    model.add_load_case(LoadCase::new(case, "LC")).unwrap();
    model.add_load(load).unwrap();
    model
        .add_combination(Combination::new(combination, "ULS", vec![(case, 1.0)]))
        .unwrap();
    model
}

fn base_model() -> Model {
    let mut model = Model::new();
    model.add_material(material()).unwrap();
    model.add_section(section()).unwrap();
    model
}

fn fix(model: &mut Model, definition: SupportDefinitionId, nodes: &[u32]) {
    model
        .add_support_definition(SupportDefinition::new(
            definition,
            "FIXED",
            Restraints::fixed(),
        ))
        .unwrap();
    for &node in nodes {
        model
            .add_support(Support::new(NodeId::new(node), definition))
            .unwrap();
    }
    model.apply_supports().unwrap();
}

#[test]
fn nodal_loads_balance() {
    let mut model = base_model();
    for (id, x) in [(1, 0.0), (2, 2.0)] {
        model
            .add_node(Node::new(NodeId::new(id), x, 0.0, 0.0))
            .unwrap();
    }
    model
        .add_member(Member::new(
            MemberId::new(3),
            NodeId::new(1),
            NodeId::new(2),
            SectionId::new(2),
            0.0,
            ElementKind::Frame,
        ))
        .unwrap();
    fix(&mut model, SupportDefinitionId::new(4), &[1]);
    let applied = [1.5, -2.0, -3.0];
    let model = with_load(
        model,
        LoadCaseId::new(5),
        CombinationId::new(6),
        Load::Nodal {
            case: LoadCaseId::new(5),
            load: NodalLoad::new(NodeId::new(2), applied, [0.0, 0.0, 0.5]),
        },
    );

    let solved = solve_model(&model, CombinationId::new(6));
    for (component, value) in applied.iter().enumerate() {
        assert!(
            (solved.reaction_sum(component) + value).abs() < 1.0e-9,
            "component {component}: {:?}",
            solved.reaction
        );
    }
    // Moment about z at the held node: the 2 kN transverse force acts 2 m out,
    // giving −4 kN·m, and the applied couple is +0.5, so the support supplies
    // +4 − 0.5.
    assert!(
        (solved.reaction[5] - 3.5).abs() < 1.0e-9,
        "{:?}",
        solved.reaction
    );
}

#[test]
fn a_member_load_balances() {
    let mut model = base_model();
    for (id, x) in [(1, 0.0), (2, 4.0)] {
        model
            .add_node(Node::new(NodeId::new(id), x, 0.0, 0.0))
            .unwrap();
    }
    model
        .add_member(Member::new(
            MemberId::new(3),
            NodeId::new(1),
            NodeId::new(2),
            SectionId::new(2),
            0.0,
            ElementKind::Frame,
        ))
        .unwrap();
    // A pin at one end and a roller at the other, with the rotations about the
    // member axis and the vertical held so the beam has no mechanism.
    model
        .add_support_definition(SupportDefinition::new(
            SupportDefinitionId::new(4),
            "PIN",
            Restraints::new(true, true, true, true, false, true),
        ))
        .unwrap();
    model
        .add_support_definition(SupportDefinition::new(
            SupportDefinitionId::new(5),
            "ROLLER",
            Restraints::new(false, true, true, false, false, false),
        ))
        .unwrap();
    model
        .add_support(Support::new(NodeId::new(1), SupportDefinitionId::new(4)))
        .unwrap();
    model
        .add_support(Support::new(NodeId::new(2), SupportDefinitionId::new(5)))
        .unwrap();
    model.apply_supports().unwrap();

    let uniform = -5.0;
    let model = with_load(
        model,
        LoadCaseId::new(6),
        CombinationId::new(7),
        Load::Member {
            case: LoadCaseId::new(6),
            load: nodris_core::model::MemberLoad::new(
                MemberId::new(3),
                [0.0, 0.0, uniform],
                [0.0; 3],
            ),
        },
    );

    let solved = solve_model(&model, CombinationId::new(7));
    // 5 kN/m over 4 m is 20 kN, half at each support.
    assert!(
        (solved.reaction_sum(2) - 20.0).abs() < 1.0e-9,
        "{:?}",
        solved.reaction
    );
    assert!(
        (solved.reaction[2] - 10.0).abs() < 1.0e-9,
        "{:?}",
        solved.reaction
    );
    assert!(
        (solved.reaction[8] - 10.0).abs() < 1.0e-9,
        "{:?}",
        solved.reaction
    );
}

/// Four nodes in a 2 m square with one edge held.
fn surface_model(shell: bool) -> Model {
    let mut model = base_model();
    for (id, x, y) in [(1, 0.0, 0.0), (2, 2.0, 0.0), (3, 2.0, 2.0), (4, 0.0, 2.0)] {
        model
            .add_node(Node::new(NodeId::new(id), x, y, 0.0))
            .unwrap();
    }
    if shell {
        model
            .add_area(Area::new(
                AreaId::new(5),
                [
                    NodeId::new(1),
                    NodeId::new(2),
                    NodeId::new(3),
                    NodeId::new(4),
                ],
                MaterialId::new(1),
                THICKNESS,
                AreaKind::Shell,
            ))
            .unwrap();
    } else {
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        model
            .add_patch(SplinePatch::unweighted(
                PatchId::new(5),
                MaterialId::new(1),
                THICKNESS,
                1,
                1,
                knots.clone(),
                knots,
                vec![
                    vec![NodeId::new(1), NodeId::new(2)],
                    vec![NodeId::new(4), NodeId::new(3)],
                ],
            ))
            .unwrap();
    }
    fix(&mut model, SupportDefinitionId::new(6), &[2, 3]);
    model
}

#[test]
fn an_area_pressure_balances() {
    let model = surface_model(true);
    let model = with_load(
        model,
        LoadCaseId::new(7),
        CombinationId::new(8),
        Load::Area {
            case: LoadCaseId::new(7),
            load: nodris_core::model::AreaLoad::new(AreaId::new(5), -2.0),
        },
    );

    let solved = solve_model(&model, CombinationId::new(8));
    // 2 kN/m² over 4 m² is 8 kN.
    assert!(
        (solved.reaction_sum(2) - 8.0).abs() < 1.0e-9,
        "{:?}",
        solved.reaction
    );
}

#[test]
fn a_patch_pressure_balances() {
    let model = surface_model(false);
    let model = with_load(
        model,
        LoadCaseId::new(7),
        CombinationId::new(8),
        Load::Patch {
            case: LoadCaseId::new(7),
            load: nodris_core::model::PatchLoad::new(PatchId::new(5), -2.0),
        },
    );

    let solved = solve_model(&model, CombinationId::new(8));
    assert!(
        (solved.reaction_sum(2) - 8.0).abs() < 1.0e-9,
        "{:?}",
        solved.reaction
    );
}

#[test]
fn a_two_case_combination_balances() {
    let mut model = base_model();
    for (id, x) in [(1, 0.0), (2, 2.0)] {
        model
            .add_node(Node::new(NodeId::new(id), x, 0.0, 0.0))
            .unwrap();
    }
    model
        .add_member(Member::new(
            MemberId::new(3),
            NodeId::new(1),
            NodeId::new(2),
            SectionId::new(2),
            0.0,
            ElementKind::Frame,
        ))
        .unwrap();
    fix(&mut model, SupportDefinitionId::new(4), &[1]);

    // One case of dead load and one of live load, factored the way a
    // combination would.
    model
        .add_load_case(LoadCase::new(LoadCaseId::new(5), "DEAD"))
        .unwrap();
    model
        .add_load_case(LoadCase::new(LoadCaseId::new(6), "LIVE"))
        .unwrap();
    model
        .add_load(Load::Nodal {
            case: LoadCaseId::new(5),
            load: NodalLoad::new(NodeId::new(2), [0.0, 0.0, -10.0], [0.0; 3]),
        })
        .unwrap();
    model
        .add_load(Load::Nodal {
            case: LoadCaseId::new(6),
            load: NodalLoad::new(NodeId::new(2), [0.0, 0.0, -4.0], [0.0; 3]),
        })
        .unwrap();
    model
        .add_combination(Combination::new(
            CombinationId::new(7),
            "ULS",
            vec![(LoadCaseId::new(5), 1.35), (LoadCaseId::new(6), 1.5)],
        ))
        .unwrap();

    let solved = solve_model(&model, CombinationId::new(7));
    let expected = 1.35 * 10.0 + 1.5 * 4.0;
    assert!(
        (solved.reaction_sum(2) - expected).abs() < 1.0e-9,
        "{:?}",
        solved.reaction
    );
}
