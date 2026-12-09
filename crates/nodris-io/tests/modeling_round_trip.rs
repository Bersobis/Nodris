//! A modeling document survives a write, a read and a snapshot.
//!
//! The section is optional on the wire, so three things have to hold at once: a
//! document with it comes back identical, a document without it is still a v1
//! document, and a snapshot taken by dropping the section leaves a model that
//! reads and analyses exactly as before.

use nodris_core::model::{ElementKind, Material, MaterialId, Model, Section, SectionId};
use nodris_core::modeling::{
    expand, AreaGenerator, BracingGenerator, BracingPattern, FrameGenerator, Grid,
    ModelingDocument, Story, DERIVED_ID_BASE,
};
use nodris_io::{
    read_model_document, write_model_document, ImportMode, ModelDocument, SCHEMA_VERSION,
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

fn modeling() -> ModelingDocument {
    let mut document = ModelingDocument::new();
    document.grids.push(Grid::new(
        1,
        "primary",
        vec![0.0, 4.0, 8.0],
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
    document.bracing.push(BracingGenerator {
        id: 2,
        name: "bay".to_string(),
        grid: 1,
        from_story: 1,
        to_story: 2,
        section: 2,
        pattern: BracingPattern::Cross,
    });
    document.areas.push(AreaGenerator {
        id: 3,
        name: "slab".to_string(),
        grid: 1,
        story: 2,
        material: MaterialId::new(1),
        thickness: 0.2,
        kind: nodris_core::model::AreaKind::Shell,
    });
    document
}

fn document() -> ModelDocument {
    ModelDocument {
        model: base_model(),
        schema_version: SCHEMA_VERSION,
        modeling: Some(modeling()),
        unknown_root: Default::default(),
    }
}

#[test]
fn a_modeling_section_survives_a_round_trip() {
    let written = write_model_document(&document()).expect("a writable document");
    let read = read_model_document(&written, ImportMode::Strict).expect("a v1 document");

    assert_eq!(read.document.modeling, Some(modeling()));
    assert_eq!(read.document.schema_version, SCHEMA_VERSION);
    // Writing what was read gives the same bytes: the codec is a fixed point.
    let again = write_model_document(&read.document).expect("a writable document");
    assert_eq!(written, again);
}

#[test]
fn a_snapshot_reads_as_v1_without_a_generator() {
    let mut snapshot = document();
    let generated = {
        let mut model = base_model();
        expand(&modeling(), &mut model).expect("a valid document");
        model
    };
    snapshot.model = generated;
    snapshot.modeling = None;

    let written = write_model_document(&snapshot).expect("a writable document");
    assert!(!written.contains("modeling"), "{written}");

    let read = read_model_document(&written, ImportMode::Strict).expect("a v1 document");
    assert!(read.document.modeling.is_none());
    assert_eq!(read.document.schema_version, SCHEMA_VERSION);
    // The geometry is still there, and it is the generated geometry.
    assert_eq!(read.document.model.nodes().len(), 12);
    assert_eq!(read.document.model.members().len(), 6);
    assert!(read
        .document
        .model
        .nodes()
        .iter()
        .all(|node| node.id.get() >= DERIVED_ID_BASE));
}

#[test]
fn re_expanding_a_snapshot_model_replaces_the_same_geometry() {
    // A snapshot has no generator, so the model must be regenerable from the
    // document it came from: expanding again has to give the same ids.
    let mut model = base_model();
    let document = modeling();
    model.apply_modeling(&document).expect("a valid document");
    let first: Vec<u32> = model.nodes().iter().map(|node| node.id.get()).collect();

    model.apply_modeling(&document).expect("a valid document");
    let second: Vec<u32> = model.nodes().iter().map(|node| node.id.get()).collect();
    assert_eq!(first, second);
}

#[test]
fn a_document_written_without_the_section_still_reads() {
    let mut document = document();
    document.modeling = None;
    let written = write_model_document(&document).expect("a writable document");
    let read = read_model_document(&written, ImportMode::Strict).expect("a v1 document");
    assert!(read.document.modeling.is_none());
    assert_eq!(read.document.model.sections().len(), 1);
}
