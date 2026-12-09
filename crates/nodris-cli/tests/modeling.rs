//! The `modeling` command, exercised through the binary.
//!
//! A CLI that only compiles is not a CLI. These tests write a document to a
//! temporary file, run the real executable, and check the exit code and the
//! file it leaves behind — which is what a script will see.

use std::path::PathBuf;
use std::process::Command;

use nodris_core::model::{ElementKind, Material, MaterialId, Model, Section, SectionId};
use nodris_core::modeling::{FrameGenerator, Grid, ModelingDocument, Story};
use nodris_io::{read_model_document, write_model_document, ImportMode, ModelDocument};

/// A temporary path that will not collide with another test run.
fn temporary(name: &str) -> PathBuf {
    let unique = std::process::id();
    std::env::temp_dir().join(format!("nodris-cli-{unique}-{name}"))
}

fn model() -> Model {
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

/// A document whose generator names a section the model does not hold.
fn blocking_document() -> ModelDocument {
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
        99,
        ElementKind::Frame,
    ));
    ModelDocument {
        model: model(),
        schema_version: nodris_io::SCHEMA_VERSION,
        modeling: Some(document),
        unknown_root: Default::default(),
    }
}

fn write(document: &ModelDocument, name: &str) -> PathBuf {
    let path = temporary(name);
    let text = write_model_document(document).expect("a writable document");
    std::fs::write(&path, text).expect("a writable file");
    path
}

fn nodris() -> Command {
    Command::new(env!("CARGO_BIN_EXE_nodris"))
}

#[test]
fn check_exits_one_on_a_blocking_issue() {
    let path = write(&blocking_document(), "blocking.json");
    let output = nodris()
        .arg("modeling")
        .arg(&path)
        .arg("--check")
        .output()
        .expect("the binary runs");

    assert_eq!(output.status.code(), Some(1));
    let text = String::from_utf8_lossy(&output.stdout);
    assert!(text.contains("blocking"), "{text}");
    assert!(text.contains("section 99"), "{text}");
}

#[test]
fn a_clean_document_exits_zero() {
    let mut document = blocking_document();
    if let Some(modeling) = document.modeling.as_mut() {
        modeling.frames[0].section = 2;
    }
    let path = write(&document, "clean.json");
    let output = nodris()
        .arg("modeling")
        .arg(&path)
        .arg("--check")
        .output()
        .expect("the binary runs");

    assert_eq!(output.status.code(), Some(0));
    assert!(output.stdout.is_empty(), "{:?}", output.stdout);
}

#[test]
fn out_writes_a_snapshot_that_reads_as_v1() {
    let mut document = blocking_document();
    if let Some(modeling) = document.modeling.as_mut() {
        modeling.frames[0].section = 2;
    }
    let path = write(&document, "snapshot-in.json");
    let out = temporary("snapshot-out.json");

    let output = nodris()
        .arg("modeling")
        .arg(&path)
        .args(["--out", out.to_str().expect("a utf-8 path")])
        .output()
        .expect("the binary runs");
    assert_eq!(output.status.code(), Some(0));

    let text = std::fs::read_to_string(&out).expect("the snapshot exists");
    assert!(!text.contains("modeling"), "{text}");
    let read = read_model_document(&text, ImportMode::Strict).expect("a v1 document");
    assert_eq!(read.document.schema_version, nodris_io::SCHEMA_VERSION);
    assert!(read.document.modeling.is_none());
    assert_eq!(
        read.document.model.nodes().len(),
        document.model.nodes().len()
    );
}

#[test]
fn json_prints_one_object_per_issue() {
    let path = write(&blocking_document(), "json.json");
    let output = nodris()
        .arg("modeling")
        .arg(&path)
        .args(["--check", "--json"])
        .output()
        .expect("the binary runs");

    assert_eq!(output.status.code(), Some(1));
    let text = String::from_utf8_lossy(&output.stdout);
    let value: serde_json::Value = serde_json::from_str(text.trim()).expect("valid JSON");
    let issues = value.as_array().expect("an array");
    assert_eq!(issues.len(), 1, "{text}");
    assert_eq!(issues[0]["severity"], "blocking");
    assert_eq!(issues[0]["object"], "frame_generator 1");
}

#[test]
fn a_document_without_modeling_is_refused() {
    let mut document = blocking_document();
    document.modeling = None;
    let path = write(&document, "no-modeling.json");
    let output = nodris()
        .arg("modeling")
        .arg(&path)
        .output()
        .expect("the binary runs");

    assert_eq!(output.status.code(), Some(2));
    let text = String::from_utf8_lossy(&output.stderr);
    assert!(text.contains("no modeling section"), "{text}");
}
