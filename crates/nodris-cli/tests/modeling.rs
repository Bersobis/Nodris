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

#[test]
fn design_check_reports_a_factor_as_indicative_only() {
    // A column with a compressive reference load, so the buckling analysis has
    // something to solve.
    let mut model = model();
    for (id, z) in [(10, 0.0), (11, 3.0)] {
        model
            .add_node(nodris_core::model::Node::new(
                nodris_core::model::NodeId::new(id),
                0.0,
                0.0,
                z,
            ))
            .expect("a fresh node");
    }
    model
        .add_member(nodris_core::model::Member::new(
            nodris_core::model::MemberId::new(12),
            nodris_core::model::NodeId::new(10),
            nodris_core::model::NodeId::new(11),
            SectionId::new(2),
            0.0,
            ElementKind::Frame,
        ))
        .expect("a fresh member");
    model
        .add_support_definition(nodris_core::model::SupportDefinition::new(
            nodris_core::model::SupportDefinitionId::new(13),
            "FIXED",
            nodris_core::model::Restraints::fixed(),
        ))
        .expect("a fresh definition");
    model
        .add_support(nodris_core::model::Support::new(
            nodris_core::model::NodeId::new(10),
            nodris_core::model::SupportDefinitionId::new(13),
        ))
        .expect("a fresh support");
    model.apply_supports().expect("valid supports");
    model
        .add_load_case(nodris_core::model::LoadCase::new(
            nodris_core::model::LoadCaseId::new(14),
            "REF",
        ))
        .expect("a fresh case");
    model
        .add_load(nodris_core::model::Load::Nodal {
            case: nodris_core::model::LoadCaseId::new(14),
            // The column runs along z, so the compression is in z.
            load: nodris_core::model::NodalLoad::new(
                nodris_core::model::NodeId::new(11),
                [0.0, 0.0, -100.0],
                [0.0; 3],
            ),
        })
        .expect("a fresh load");
    model
        .add_combination(nodris_core::model::Combination::new(
            nodris_core::model::CombinationId::new(15),
            "REF",
            vec![(nodris_core::model::LoadCaseId::new(14), 1.0)],
        ))
        .expect("a fresh combination");

    let document = ModelDocument {
        model,
        schema_version: nodris_io::SCHEMA_VERSION,
        modeling: None,
        unknown_root: Default::default(),
    };
    let path = write(&document, "design.json");

    let output = nodris()
        .arg("design-check")
        .arg(&path)
        .args(["--combination", "15"])
        .output()
        .expect("the binary runs");
    assert_eq!(
        output.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );

    let text = String::from_utf8_lossy(&output.stdout);
    assert!(text.contains("basis: indicative"), "{text}");
    assert!(text.contains("not a code check"), "{text}");
    assert!(text.contains("not checked"), "{text}");
}

/// A legacy document: no version field, and one field this build does not know.
const LEGACY: &str = r#"{
  "nodes": [{"id": 1, "x": 0, "y": 0, "z": 0}, {"id": 2, "x": 4, "y": 0, "z": 0}],
  "materials": [{"id": 1, "name": "S355", "density": 7850, "elasticModulus": 210000000, "poissonRatio": 0.3}],
  "sections": [{"id": 2, "name": "IPE 300", "material": 1, "area": 0.00538, "inertiaY": 0.00008356,
                "inertiaZ": 0.00000604, "torsionConstant": 0.000000201, "warpingConstant": 0.0000000879}],
  "members": [{"id": 3, "start": 1, "end": 2, "section": 2, "rotation": 0, "kind": "frame"}],
  "reviewer": "A. Engineer"
}"#;

#[test]
fn migrate_writes_a_new_v1_document() {
    let input = temporary("legacy.json");
    std::fs::write(&input, LEGACY).expect("a writable fixture");
    let out = temporary("migrated.json");

    let output = nodris()
        .arg("migrate")
        .arg(&input)
        .args(["--out", out.to_str().expect("a utf-8 path")])
        .output()
        .expect("the binary runs");
    assert_eq!(
        output.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );

    let text = std::fs::read_to_string(&out).expect("the new document");
    assert!(text.contains("\"schemaVersion\": 1"), "{text}");
    // The field this build does not know survives the rewrite.
    assert!(text.contains("A. Engineer"), "{text}");
    // And the input is untouched.
    assert_eq!(std::fs::read_to_string(&input).expect("the input"), LEGACY);
}

#[test]
fn migrate_refuses_to_write_over_its_input() {
    let input = temporary("legacy-in-place.json");
    std::fs::write(&input, LEGACY).expect("a writable fixture");

    let output = nodris()
        .arg("migrate")
        .arg(&input)
        .args(["--out", input.to_str().expect("a utf-8 path")])
        .output()
        .expect("the binary runs");

    assert_eq!(output.status.code(), Some(2));
    let text = String::from_utf8_lossy(&output.stderr);
    assert!(text.contains("refusing to write over the input"), "{text}");
    assert_eq!(std::fs::read_to_string(&input).expect("the input"), LEGACY);
}

#[test]
fn fingerprint_is_stable_and_sixteen_hex_digits() {
    let path = write(&blocking_document(), "fingerprint.json");

    let first = nodris()
        .arg("fingerprint")
        .arg(&path)
        .output()
        .expect("the binary runs");
    assert_eq!(first.status.code(), Some(0));
    let text = String::from_utf8_lossy(&first.stdout).trim().to_string();
    assert_eq!(text.len(), 16, "{text}");
    assert!(text.chars().all(|character| character.is_ascii_hexdigit()));

    // The same document gives the same fingerprint on a second run.
    let second = nodris()
        .arg("fingerprint")
        .arg(&path)
        .output()
        .expect("the binary runs");
    assert_eq!(String::from_utf8_lossy(&second.stdout).trim(), text);
}

/// A document with one node at `x`, for comparing two positions.
fn document_with_node_at(x: f64) -> ModelDocument {
    let mut document = blocking_document();
    let mut with_node = model();
    with_node
        .add_node(nodris_core::model::Node::new(
            nodris_core::model::NodeId::new(1),
            x,
            0.0,
            0.0,
        ))
        .expect("a fresh node");
    document.model = with_node;
    document
}

#[test]
fn diff_reports_one_changed_node_and_exits_one() {
    let left = write(&document_with_node_at(0.0), "diff-left.json");
    let right = write(&document_with_node_at(1.0), "diff-right.json");

    let output = nodris()
        .arg("diff")
        .arg(&left)
        .arg(&right)
        .output()
        .expect("the binary runs");

    assert_eq!(
        output.status.code(),
        Some(1),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8_lossy(&output.stdout);
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 1, "{text}");
    assert_eq!(lines[0], "node 1: changed", "{text}");
}

#[test]
fn diff_of_a_document_with_itself_is_silent() {
    let path = write(&blocking_document(), "diff-same.json");
    let output = nodris()
        .arg("diff")
        .arg(&path)
        .arg(&path)
        .output()
        .expect("the binary runs");
    assert_eq!(output.status.code(), Some(0));
    assert!(output.stdout.is_empty(), "{:?}", output.stdout);
}

#[test]
fn csv_export_and_import_round_trip_through_the_commands() {
    let model_file = write(&document_with_node_at(2.0), "csv-model.json");
    let tables = temporary("tables.csv");
    let back = temporary("csv-back.json");

    let exported = nodris()
        .arg("export-csv")
        .arg(&model_file)
        .args(["--out", tables.to_str().expect("a utf-8 path")])
        .output()
        .expect("the binary runs");
    assert_eq!(
        exported.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&exported.stderr)
    );
    let text = std::fs::read_to_string(&tables).expect("the tables");
    assert!(text.starts_with("# nodes\nid,x,y,z\n"), "{text}");

    let imported = nodris()
        .arg("import-csv")
        .arg(&tables)
        .args(["--out", back.to_str().expect("a utf-8 path")])
        .output()
        .expect("the binary runs");
    assert_eq!(
        imported.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&imported.stderr)
    );

    // The document that comes back reads and holds the same node.
    let read = nodris()
        .arg("fingerprint")
        .arg(&back)
        .output()
        .expect("the binary runs");
    assert_eq!(read.status.code(), Some(0));
    assert_eq!(String::from_utf8_lossy(&read.stdout).trim().len(), 16);
}
