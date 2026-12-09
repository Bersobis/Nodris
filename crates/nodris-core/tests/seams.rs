//! Seam coupling and equilibrium, through the public analysis API.
//!
//! Three models are solved end to end: a conforming two-patch strip, the same
//! strip with its seam duplicated and tied, and a frame hanging off a shell.
//! Each one has to balance its own load, and the tied strip has to reproduce
//! the conforming one rather than merely look similar: a tie that softens the
//! seam would show up as a larger displacement at the same load.

use nodris_core::model::{
    Area, AreaId, AreaKind, Combination, CombinationId, ElementKind, Load, LoadCase, LoadCaseId,
    Material, MaterialId, Member, MemberId, Model, NodalLoad, Node, NodeId, PatchEdge, PatchId,
    PatchTie, PatchTieId, Restraints, Section, SectionId, SplinePatch, Support, SupportDefinition,
    SupportDefinitionId,
};
use nodris_core::{assemble_stiffness, reactions, solve, ElementSet, LoadPlan, TieKind};

const DOF_PER_NODE: usize = 6;
const MODULUS: f64 = 210_000_000.0;
const POISSON: f64 = 0.3;
const DENSITY: f64 = 7850.0;
const THICKNESS: f64 = 0.02;

fn material() -> Material {
    Material::from_mpa(
        MaterialId::new(1),
        "S355",
        DENSITY,
        MODULUS / 1000.0,
        POISSON,
    )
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

/// How the seam of the strip is built.
#[derive(Clone, Copy, PartialEq)]
enum Seam {
    /// Both patches share the seam control points.
    Shared,
    /// The seam is duplicated and a tie is declared.
    Tied,
}

/// Two patches forming a strip two metres long, with the left edge held.
///
/// Nodes 1 and 2 are the left edge, 3 and 4 the seam, 5 and 6 the right edge.
/// A tied model duplicates the seam as nodes 8 and 9.
fn strip(seam: Seam) -> Model {
    let mut model = Model::new();
    model.add_material(material()).unwrap();
    for (id, x, y) in [
        (1, 0.0, 0.0),
        (2, 0.0, 1.0),
        (3, 1.0, 0.0),
        (4, 1.0, 1.0),
        (5, 2.0, 0.0),
        (6, 2.0, 1.0),
    ] {
        model
            .add_node(Node::new(NodeId::new(id), x, y, 0.0))
            .unwrap();
    }
    let knots = vec![0.0, 0.0, 1.0, 1.0];
    model
        .add_patch(SplinePatch::unweighted(
            PatchId::new(7),
            MaterialId::new(1),
            THICKNESS,
            1,
            1,
            knots.clone(),
            knots.clone(),
            vec![
                vec![NodeId::new(1), NodeId::new(2)],
                vec![NodeId::new(3), NodeId::new(4)],
            ],
        ))
        .unwrap();

    let (seam_0, seam_1) = if seam == Seam::Shared {
        (NodeId::new(3), NodeId::new(4))
    } else {
        model
            .add_node(Node::new(NodeId::new(8), 1.0, 0.0, 0.0))
            .unwrap();
        model
            .add_node(Node::new(NodeId::new(9), 1.0, 1.0, 0.0))
            .unwrap();
        (NodeId::new(8), NodeId::new(9))
    };
    model
        .add_patch(SplinePatch::unweighted(
            PatchId::new(10),
            MaterialId::new(1),
            THICKNESS,
            1,
            1,
            knots.clone(),
            knots,
            vec![vec![seam_0, seam_1], vec![NodeId::new(5), NodeId::new(6)]],
        ))
        .unwrap();
    if seam == Seam::Tied {
        model
            .add_patch_tie(PatchTie::new(
                PatchTieId::new(11),
                PatchId::new(7),
                PatchEdge::Xi1,
                PatchId::new(10),
                PatchEdge::Xi0,
            ))
            .unwrap();
    }

    model
        .add_support_definition(SupportDefinition::new(
            SupportDefinitionId::new(12),
            "FIXED",
            Restraints::fixed(),
        ))
        .unwrap();
    for node in [1, 2] {
        model
            .add_support(Support::new(
                NodeId::new(node),
                SupportDefinitionId::new(12),
            ))
            .unwrap();
    }
    model.apply_supports().unwrap();
    model
}

/// A strip with a transverse tip load, solved through the public API.
fn solve_strip(model: &Model, load: f64) -> (ElementSet, Vec<f64>) {
    let mut set = ElementSet::build(model).expect("a valid strip");
    set.apply_supports(model);
    let mut force = vec![0.0; set.dof_count()];
    for node in [4, 5] {
        force[node * DOF_PER_NODE + 2] = load;
    }
    let displacement =
        solve(&set, assemble_stiffness(&set), &force).expect("the strip is solvable");
    (set, displacement)
}

#[test]
fn a_conforming_two_patch_strip_balances_its_load() {
    let model = strip(Seam::Shared);
    let (set, displacement) = solve_strip(&model, -1.0);

    assert_eq!(set.len(), 2);
    let mut force = vec![0.0; set.dof_count()];
    for node in [4, 5] {
        force[node * DOF_PER_NODE + 2] = -1.0;
    }
    let reaction = reactions(&set, &displacement, &force).expect("matching vectors");

    // The two held nodes carry the tip load between them, and nothing else
    // takes any of it.
    let vertical: f64 = (0..set.node_count())
        .map(|node| reaction[node * DOF_PER_NODE + 2])
        .sum();
    assert!((vertical - 2.0).abs() < 1.0e-9, "{reaction:?}");
    let along_x: f64 = (0..set.node_count())
        .map(|node| reaction[node * DOF_PER_NODE])
        .sum();
    assert!(along_x.abs() < 1.0e-9, "{reaction:?}");

    // The strip deflects downwards, so the load path is real.
    assert!(displacement[4 * DOF_PER_NODE + 2] < 0.0);
}

#[test]
fn a_tied_strip_does_not_soften_the_seam() {
    let conforming = strip(Seam::Shared);
    let tied = strip(Seam::Tied);

    let (conforming_set, conforming_displacement) = solve_strip(&conforming, -1.0);
    let (tied_set, tied_displacement) = solve_strip(&tied, -1.0);

    // The tie adds nodes but no unknown.
    assert_eq!(
        tied_set.equations().equation_count(),
        conforming_set.equations().equation_count()
    );
    assert_eq!(tied_set.ties().len(), 2 * DOF_PER_NODE);
    assert_eq!(
        tied_set.ties().kind(6 * DOF_PER_NODE),
        Some(TieKind::PatchToPatch)
    );

    // Every node the two models share moves the same way: the tie reproduces
    // the shared-control-point seam rather than approximating it.
    for node in 0..6 {
        for component in 0..DOF_PER_NODE {
            let dof = node * DOF_PER_NODE + component;
            let expected = conforming_displacement[dof];
            let actual = tied_displacement[dof];
            assert!(
                (actual - expected).abs() <= 1.0e-9 * expected.abs().max(1.0),
                "node {node} component {component}: {actual} against {expected}"
            );
        }
    }

    // The duplicated seam follows the master edge, including the rotation.
    for (slave, master) in [(6usize, 2usize), (7, 3)] {
        for component in 0..DOF_PER_NODE {
            assert_eq!(
                tied_displacement[slave * DOF_PER_NODE + component],
                tied_displacement[master * DOF_PER_NODE + component]
            );
        }
    }

    // And the tied model still balances its load.
    let mut force = vec![0.0; tied_set.dof_count()];
    for node in [4, 5] {
        force[node * DOF_PER_NODE + 2] = -1.0;
    }
    let reaction = reactions(&tied_set, &tied_displacement, &force).expect("matching vectors");
    let vertical: f64 = (0..tied_set.node_count())
        .map(|node| reaction[node * DOF_PER_NODE + 2])
        .sum();
    assert!((vertical - 2.0).abs() < 1.0e-9, "{reaction:?}");
}

/// A shell with a frame hanging off one corner, loaded at its tip.
fn frame_and_shell() -> Model {
    let mut model = Model::new();
    model.add_material(material()).unwrap();
    model.add_section(section()).unwrap();
    for (id, x, y) in [(1, 0.0, 0.0), (2, 0.0, 1.0), (3, 2.0, 0.0), (4, 2.0, 1.0)] {
        model
            .add_node(Node::new(NodeId::new(id), x, y, 0.0))
            .unwrap();
    }
    model
        .add_node(Node::new(NodeId::new(5), 0.0, 0.0, 2.0))
        .unwrap();
    model
        .add_area(Area::new(
            AreaId::new(6),
            [
                NodeId::new(1),
                NodeId::new(3),
                NodeId::new(4),
                NodeId::new(2),
            ],
            MaterialId::new(1),
            THICKNESS,
            AreaKind::Shell,
        ))
        .unwrap();
    model
        .add_member(Member::new(
            MemberId::new(7),
            NodeId::new(1),
            NodeId::new(5),
            SectionId::new(2),
            0.0,
            ElementKind::Frame,
        ))
        .unwrap();
    model
        .add_support_definition(SupportDefinition::new(
            SupportDefinitionId::new(8),
            "FIXED",
            Restraints::fixed(),
        ))
        .unwrap();
    for node in [3, 4] {
        model
            .add_support(Support::new(NodeId::new(node), SupportDefinitionId::new(8)))
            .unwrap();
    }
    // A frame hanging off a shell can spin about its own axis: the frame's
    // torsion is the only thing resisting it, and a shell has no drilling
    // stiffness to anchor the other end. A real connection stops that spin, so
    // the tip is held about the member axis.
    model
        .add_support_definition(SupportDefinition::new(
            SupportDefinitionId::new(9),
            "NO SPIN",
            Restraints::new(false, false, false, false, false, true),
        ))
        .unwrap();
    model
        .add_support(Support::new(NodeId::new(5), SupportDefinitionId::new(9)))
        .unwrap();
    model.apply_supports().unwrap();
    model
}

#[test]
fn a_mixed_frame_shell_model_balances_its_load() {
    let model = frame_and_shell();
    let mut set = ElementSet::build(&model).expect("a valid frame and shell");
    set.apply_supports(&model);
    assert_eq!(set.len(), 2);

    let applied = [1.0, 2.0, -3.0];
    let mut force = vec![0.0; set.dof_count()];
    for (component, value) in applied.iter().enumerate() {
        force[4 * DOF_PER_NODE + component] = *value;
    }
    let displacement =
        solve(&set, assemble_stiffness(&set), &force).expect("the model is solvable");
    let reaction = reactions(&set, &displacement, &force).expect("matching vectors");

    // Every translation balances.
    for (component, value) in applied.iter().enumerate() {
        let total: f64 = (0..set.node_count())
            .map(|node| reaction[node * DOF_PER_NODE + component])
            .sum();
        assert!(
            (total + value).abs() < 1.0e-8,
            "component {component}: {reaction:?}"
        );
    }

    // The load travelled: the tip moved. Its direction is not asserted
    // component by component, because the transverse load deflects the plate
    // and the plate's Poisson contraction pulls the base back against the
    // smaller of the two transverse forces.
    let tip = 4 * DOF_PER_NODE;
    let moved = displacement[tip..tip + 3]
        .iter()
        .fold(0.0_f64, |largest, value| largest.max(value.abs()));
    assert!(moved > 1.0e-3, "{:?}", &displacement[tip..tip + 3]);
}

/// Adds a transverse nodal load in a case of its own, factored once.
fn with_seam_load(mut model: Model, node: NodeId, load: f64) -> Model {
    model
        .add_load_case(LoadCase::new(LoadCaseId::new(20), "SEAM"))
        .unwrap();
    model
        .add_load(Load::Nodal {
            case: LoadCaseId::new(20),
            load: NodalLoad::new(node, [0.0, 0.0, load], [0.0; 3]),
        })
        .unwrap();
    model
        .add_combination(Combination::new(
            CombinationId::new(21),
            "ULS",
            vec![(LoadCaseId::new(20), 1.0)],
        ))
        .unwrap();
    model
}

#[test]
fn a_load_on_a_tied_seam_reaches_the_same_place() {
    // The same 3 kN pull, applied to the seam of each model: at the shared
    // node in the conforming one, at the duplicated node in the tied one.
    let conforming = with_seam_load(strip(Seam::Shared), NodeId::new(3), -3.0);
    let tied = with_seam_load(strip(Seam::Tied), NodeId::new(8), -3.0);

    let mut conforming_set = ElementSet::build(&conforming).expect("a valid strip");
    conforming_set.apply_supports(&conforming);
    let mut tied_set = ElementSet::build(&tied).expect("a valid strip");
    tied_set.apply_supports(&tied);

    let conforming_plan =
        LoadPlan::build(&conforming, CombinationId::new(21)).expect("a valid combination");
    let tied_plan = LoadPlan::build(&tied, CombinationId::new(21)).expect("a valid combination");
    let conforming_load = conforming_plan
        .right_hand_side(&conforming, &conforming_set)
        .expect("the load reaches the seam");
    let tied_load = tied_plan
        .right_hand_side(&tied, &tied_set)
        .expect("the tied load follows its masters");

    // Nothing is lost on the way through the tie.
    let conforming_total: f64 = conforming_load.iter().sum();
    let tied_total: f64 = tied_load.iter().sum();
    assert!((conforming_total + 3.0).abs() < 1.0e-12);
    assert!((tied_total - conforming_total).abs() < 1.0e-12);

    let conforming_displacement = solve(
        &conforming_set,
        assemble_stiffness(&conforming_set),
        &conforming_load,
    )
    .expect("the conforming strip solves");
    let tied_displacement =
        solve(&tied_set, assemble_stiffness(&tied_set), &tied_load).expect("the tied strip solves");

    // The two models move the same way, so the tie put the load where the
    // shared control point would have put it.
    for node in 0..6 {
        for component in 0..DOF_PER_NODE {
            let dof = node * DOF_PER_NODE + component;
            let expected = conforming_displacement[dof];
            let actual = tied_displacement[dof];
            assert!(
                (actual - expected).abs() <= 1.0e-9 * expected.abs().max(1.0),
                "node {node} component {component}: {actual} against {expected}"
            );
        }
    }
}
