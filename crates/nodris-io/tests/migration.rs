//! Migration is a data-loss boundary, so it is tested as one.
//!
//! A legacy document may carry fields this build has never heard of, at the
//! root, inside an object and inside an array element. Migration must rewrite
//! the version and nothing else: a field that survives at the root and vanishes
//! one level down is the worst kind of loss, because the file still reads.

use nodris_core::math::Real;
use nodris_io::json::{self, Json};
use nodris_io::{
    migrate_model_text, read_model_document, write_model_document, ImportMode, ImportNoteKind,
    ModelDocument, SCHEMA_VERSION,
};

/// A v0 document with unknown fields at three depths.
const LEGACY: &str = r#"{
  "nodes": [
    { "id": 1, "x": 0, "y": 0, "z": 0, "tag": "base" },
    { "id": 2, "x": 4, "y": 0, "z": 0 }
  ],
  "materials": [
    { "id": 1, "name": "S355", "density": 7850, "elasticModulus": 210000000, "poissonRatio": 0.3,
      "supplier": { "name": "mill", "certificate": "3.1" } }
  ],
  "sections": [
    { "id": 2, "name": "IPE 300", "material": 1, "area": 0.00538, "inertiaY": 0.00008356,
      "inertiaZ": 0.00000604, "torsionConstant": 0.000000201, "warpingConstant": 0.0000000879 }
  ],
  "members": [
    { "id": 3, "start": 1, "end": 2, "section": 2, "rotation": 0, "kind": "frame",
      "phase": "existing" }
  ],
  "project": { "name": "hangar", "revision": { "code": "B", "date": "2026-01-04" } },
  "reviewer": "A. Engineer"
}"#;

fn number(value: &Json) -> Real {
    value.as_number().expect("a number")
}

#[test]
fn migration_rewrites_the_version_and_nothing_else() {
    let migration = migrate_model_text(LEGACY).expect("a readable legacy document");
    assert_eq!(migration.from_version, 0);
    assert_eq!(migration.to_version, SCHEMA_VERSION);
    assert!(migration
        .notes
        .iter()
        .any(|note| note.kind == ImportNoteKind::Migrated));

    let migrated = json::parse(&migration.text).expect("migration writes valid JSON");
    assert_eq!(
        number(migrated.get("schemaVersion").expect("a version")),
        1.0
    );
}

#[test]
fn unknown_fields_survive_at_every_depth() {
    let migration = migrate_model_text(LEGACY).expect("a readable legacy document");
    let migrated = json::parse(&migration.text).expect("valid JSON");

    // Root.
    assert_eq!(
        migrated.get("reviewer").and_then(Json::as_str),
        Some("A. Engineer")
    );
    // Nested object at the root.
    let project = migrated.get("project").expect("the project survived");
    assert_eq!(project.get("name").and_then(Json::as_str), Some("hangar"));
    let revision = project.get("revision").expect("the nested revision");
    assert_eq!(revision.get("code").and_then(Json::as_str), Some("B"));
    // Inside an array element.
    let nodes = migrated
        .get("nodes")
        .and_then(Json::as_array)
        .expect("the nodes");
    assert_eq!(nodes[0].get("tag").and_then(Json::as_str), Some("base"));
    let members = migrated
        .get("members")
        .and_then(Json::as_array)
        .expect("the members");
    assert_eq!(
        members[0].get("phase").and_then(Json::as_str),
        Some("existing")
    );
    // Inside an object inside an array element.
    let materials = migrated
        .get("materials")
        .and_then(Json::as_array)
        .expect("the materials");
    let supplier = materials[0].get("supplier").expect("the supplier");
    assert_eq!(
        supplier.get("certificate").and_then(Json::as_str),
        Some("3.1")
    );
}

#[test]
fn the_migrated_document_reads_as_v1_and_keeps_what_strict_refuses() {
    let migration = migrate_model_text(LEGACY).expect("a readable legacy document");

    // Strict import refuses the unknown root field, which is what strict means.
    assert!(read_model_document(&migration.text, ImportMode::Strict).is_err());

    // Permissive import reads it and keeps the field for the next write, which
    // is why migration must not drop it.
    let read = read_model_document(&migration.text, ImportMode::Permissive)
        .expect("a migrated document is a v1 document");
    assert_eq!(read.document.schema_version, SCHEMA_VERSION);
    assert_eq!(read.document.model.nodes().len(), 2);
    assert_eq!(read.document.model.members().len(), 1);
    assert!(read.document.unknown_root.contains_key("project"));
    assert!(read.document.unknown_root.contains_key("reviewer"));
}

#[test]
fn migrating_twice_changes_nothing() {
    let once = migrate_model_text(LEGACY).expect("a readable legacy document");
    let twice = migrate_model_text(&once.text).expect("a v1 document migrates too");
    assert_eq!(once.text, twice.text);
    assert_eq!(twice.from_version, SCHEMA_VERSION);
    assert!(twice
        .notes
        .iter()
        .any(|note| note.kind == ImportNoteKind::AlreadyCurrent));
}

#[test]
fn a_current_document_keeps_its_own_unknown_fields() {
    // The reader drops nested unknowns from the model but keeps root ones; the
    // migration rewrites the tree, so nothing is lost either way.
    let mut document = ModelDocument {
        model: nodris_core::model::Model::new(),
        schema_version: SCHEMA_VERSION,
        modeling: None,
        unknown_root: Default::default(),
    };
    let text = write_model_document(&document).expect("a writable document");
    document.unknown_root.insert(
        "reviewer".to_string(),
        serde_json::Value::String("A. Engineer".to_string()),
    );
    let with_unknown = write_model_document(&document).expect("a writable document");
    assert!(with_unknown.contains("reviewer"));

    let migration = migrate_model_text(&with_unknown).expect("a v1 document");
    let migrated = json::parse(&migration.text).expect("valid JSON");
    assert_eq!(
        migrated.get("reviewer").and_then(Json::as_str),
        Some("A. Engineer")
    );
    assert_ne!(text, with_unknown);
}
