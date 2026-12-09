//! Expansion through the public API: counts, idempotence, reserved ids.
//!
//! The modeling layer is where a duplicate id or a stale derived object is
//! easiest to introduce and hardest to notice, because the model still looks
//! plausible. These tests compare whole models rather than counts alone: the
//! same document expanded twice has to give the same coordinates, the same
//! connectivity and the same ids, not merely the same number of each.

use nodris_core::model::{
    Area, AreaId, AreaKind, ElementKind, Material, MaterialId, Member, MemberId, Model, Node,
    NodeId, Section, SectionId,
};
use nodris_core::modeling::{
    AreaGenerator, FrameGenerator, Grid, ModelingDocument, Story, DERIVED_ID_BASE,
};

fn base_model() -> Model {
    let mut model = Model::new();
    model
        .add_material(Material::from_mpa(
            MaterialId::new(1),
            "S355",
            7850.0,
            210_000.0,
            0.3,
        ))
        .expect("a fresh material");
    model
        .add_section(Section::new(
            SectionId::new(2),
            "IPE 300",
            MaterialId::new(1),
            5.38e-3,
            8.356e-5,
            6.04e-6,
            2.01e-7,
            1.0e-7,
        ))
        .expect("a fresh section");
    model
}

/// Two stories, a 2 by 2 grid, columns on every grid point, a slab on the first
/// floor.
fn document() -> ModelingDocument {
    let mut document = ModelingDocument::new();
    document.grids.push(Grid::new(
        1,
        "primary",
        vec![0.0, 4.0],
        vec![0.0, 4.0],
        vec![0.0],
    ));
    document.stories.push(Story::new(1, "ground", 0.0));
    document.stories.push(Story::new(2, "first", 3.0));
    document.frames.push(FrameGenerator::new(
        1,
        "columns",
        1,
        1,
        2,
        2,
        ElementKind::Frame,
    ));
    document.areas.push(AreaGenerator {
        id: 2,
        name: "slab".to_string(),
        grid: 1,
        story: 2,
        material: MaterialId::new(1),
        thickness: 0.2,
        kind: AreaKind::Shell,
    });
    document
}

/// Everything about the generated geometry that a bug would change.
fn shape(model: &Model) -> Vec<String> {
    let mut lines: Vec<String> = model
        .nodes()
        .iter()
        .map(|node| format!("n{} {} {} {}", node.id.get(), node.x, node.y, node.z))
        .collect();
    lines.extend(model.members().iter().map(|member| {
        format!(
            "m{} {} {} s{}",
            member.id.get(),
            member.start.get(),
            member.end.get(),
            member.section.get()
        )
    }));
    lines.extend(model.areas().iter().map(|area| {
        format!(
            "a{} {:?} t{}",
            area.id.get(),
            area.nodes.map(|node| node.get()),
            area.thickness
        )
    }));
    lines
}

#[test]
fn expansion_counts_match_the_document() {
    let mut model = base_model();
    let expansion = model.apply_modeling(&document()).expect("a valid document");

    // Four grid points on two levels, one column per point, one slab cell.
    assert_eq!(expansion.nodes, 8);
    assert_eq!(expansion.members, 4);
    assert_eq!(expansion.areas, 1);
    assert_eq!(model.nodes().len(), 8);
    assert_eq!(model.members().len(), 4);
    assert_eq!(model.areas().len(), 1);
}

#[test]
fn expanding_twice_leaves_the_same_model() {
    let mut model = base_model();
    let document = document();
    model.apply_modeling(&document).expect("a valid document");
    let first = shape(&model);

    model.apply_modeling(&document).expect("a valid document");
    let second = shape(&model);

    assert_eq!(first, second);
}

#[test]
fn derived_ids_never_collide_with_user_ids() {
    let mut model = base_model();
    // A user-drawn pair of nodes and a member, well inside the reserved range's
    // neighbourhood.
    for (id, x) in [(1, 20.0), (2, 24.0)] {
        model
            .add_node(Node::new(NodeId::new(id), x, 0.0, 0.0))
            .expect("a fresh node");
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
        .expect("a fresh member");

    model.apply_modeling(&document()).expect("a valid document");

    for node in model.nodes() {
        if node.id.get() >= DERIVED_ID_BASE {
            assert!(node.id.get() > 3, "{}", node.id.get());
        }
    }
    let derived: Vec<u32> = model
        .nodes()
        .iter()
        .filter(|node| node.id.get() >= DERIVED_ID_BASE)
        .map(|node| node.id.get())
        .collect();
    assert_eq!(derived.len(), 8);
    // The user's two nodes are still the only ones below the base.
    let user: Vec<u32> = model
        .nodes()
        .iter()
        .filter(|node| node.id.get() < DERIVED_ID_BASE)
        .map(|node| node.id.get())
        .collect();
    assert_eq!(user, vec![1, 2]);
}

#[test]
fn a_generated_node_is_shared_by_every_generator_that_reaches_it() {
    let mut model = base_model();
    let mut document = document();
    // A second column line on the same grid and stories: it must reuse the
    // nodes rather than adding another set at the same coordinates.
    document.frames.push(FrameGenerator::new(
        3,
        "columns again",
        1,
        1,
        2,
        2,
        ElementKind::Frame,
    ));

    let expansion = model.apply_modeling(&document).expect("a valid document");
    assert_eq!(expansion.nodes, 8, "the second line must not add nodes");
    assert_eq!(expansion.members, 8, "it does add its own columns");
}

#[test]
fn an_empty_document_leaves_the_user_model_alone() {
    let mut model = base_model();
    model
        .add_node(Node::new(NodeId::new(1), 0.0, 0.0, 0.0))
        .expect("a fresh node");
    model
        .add_area(Area::new(
            AreaId::new(2),
            [NodeId::new(1); 4],
            MaterialId::new(1),
            0.2,
            AreaKind::Shell,
        ))
        .expect("a fresh area");

    let expansion = model
        .apply_modeling(&ModelingDocument::new())
        .expect("an empty document");
    assert_eq!(expansion.nodes, 0);
    assert_eq!(model.nodes().len(), 1);
    assert_eq!(model.areas().len(), 1);
}
