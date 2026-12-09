//! Validating a document against the published schema.
//!
//! The reader already refuses a bad field when it reaches it, one field at a
//! time. This module does the opposite: it walks the document against
//! `schema/model-v1.schema.json` before the reader sees it, so a document whose
//! shape is wrong is reported as a path and an expected type rather than as
//! whatever the reader happened to trip over first.
//!
//! The published schema uses a small subset of JSON Schema — `type`,
//! `properties`, `required`, `additionalProperties`, `items`, `enum`, `const`,
//! `oneOf`, `$ref` and the array and number bounds. That subset is what this
//! module interprets; a keyword outside it is ignored rather than guessed at.

use std::fmt;

use nodris_core::math::Real;

use crate::json::Json;

/// One place the document and the schema disagree.
#[derive(Clone, Debug, PartialEq)]
pub struct Violation {
    /// Where in the document, as a JSON path from the root.
    pub path: String,
    /// What the schema wanted there.
    pub expected: String,
    /// What the document has.
    pub found: String,
}

impl fmt::Display for Violation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}: expected {}, found {}",
            self.path, self.expected, self.found
        )
    }
}

impl std::error::Error for Violation {}

/// How much of the schema to enforce.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    /// Types, enums and constants. Unknown fields and missing ones are left to
    /// the reader, which reports them with better messages.
    Types,
    /// Everything the schema states, including `required` and
    /// `additionalProperties`.
    Strict,
}

/// Validates a document against a schema, reporting the first disagreement.
pub fn validate(schema: &Json, document: &Json, mode: Mode) -> Result<(), Violation> {
    check(schema, document, "$", schema, mode)
}

/// Validates a document against the bundled v1 schema.
pub fn validate_model(document: &Json, mode: Mode) -> Result<(), Violation> {
    let schema = crate::json::parse(crate::interchange::MODEL_SCHEMA_V1)
        .expect("the bundled schema is valid JSON");
    validate(&schema, document, mode)
}

fn check(
    schema: &Json,
    value: &Json,
    path: &str,
    root: &Json,
    mode: Mode,
) -> Result<(), Violation> {
    if let Some(reference) = schema.get("$ref").and_then(Json::as_str) {
        let target = resolve(root, reference)
            .ok_or_else(|| violation(path, format!("a definition for {reference}"), value))?;
        return check(target, value, path, root, mode);
    }

    if let Some(constant) = schema.get("const") {
        if !same(constant, value) {
            return Err(violation(path, constant.write_compact(), value));
        }
    }

    if let Some(allowed) = schema.get("enum").and_then(Json::as_array) {
        if !allowed.iter().any(|candidate| same(candidate, value)) {
            return Err(violation(
                path,
                format!(
                    "one of [{}]",
                    allowed
                        .iter()
                        .map(Json::write_compact)
                        .collect::<Vec<_>>()
                        .join(", ")
                ),
                value,
            ));
        }
    }

    if let Some(options) = schema.get("oneOf").and_then(Json::as_array) {
        let matches = options
            .iter()
            .filter(|option| check(option, value, path, root, mode).is_ok())
            .count();
        if matches != 1 {
            return Err(violation(
                path,
                format!(
                    "exactly one of {} alternatives ({matches} matched)",
                    options.len()
                ),
                value,
            ));
        }
    }

    if let Some(kind) = schema.get("type").and_then(Json::as_str) {
        if !has_type(value, kind) {
            return Err(violation(path, kind.to_string(), value));
        }
    }

    match value {
        Json::Object(map) => {
            if let Some(properties) = schema.get("properties").and_then(Json::as_object) {
                for (key, child) in map {
                    match properties.get(key) {
                        Some(child_schema) => {
                            check(child_schema, child, &field(path, key), root, mode)?
                        }
                        None => {
                            let closed = schema
                                .get("additionalProperties")
                                .and_then(Json::as_bool)
                                .map(|allowed| !allowed)
                                .unwrap_or(false);
                            if closed && mode == Mode::Strict {
                                return Err(Violation {
                                    path: field(path, key),
                                    expected: "no field here".to_string(),
                                    found: "a field the schema does not name".to_string(),
                                });
                            }
                        }
                    }
                }
            }
            if mode == Mode::Strict {
                if let Some(required) = schema.get("required").and_then(Json::as_array) {
                    for name in required.iter().filter_map(Json::as_str) {
                        if !map.contains_key(name) {
                            return Err(Violation {
                                path: field(path, name),
                                expected: "a required field".to_string(),
                                found: "nothing".to_string(),
                            });
                        }
                    }
                }
            }
        }
        Json::Array(values) => {
            if let Some(items) = schema.get("items") {
                for (index, item) in values.iter().enumerate() {
                    check(items, item, &format!("{path}[{index}]"), root, mode)?;
                }
            }
            if mode == Mode::Strict {
                if let Some(maximum) = schema.get("maxItems").and_then(Json::as_number) {
                    if values.len() as Real > maximum {
                        return Err(Violation {
                            path: path.to_string(),
                            expected: format!("at most {maximum} items"),
                            found: format!("{} items", values.len()),
                        });
                    }
                }
                if let Some(minimum) = schema.get("minItems").and_then(Json::as_number) {
                    if (values.len() as Real) < minimum {
                        return Err(Violation {
                            path: path.to_string(),
                            expected: format!("at least {minimum} items"),
                            found: format!("{} items", values.len()),
                        });
                    }
                }
            }
        }
        Json::Number(number) => {
            if let Some(minimum) = schema.get("minimum").and_then(Json::as_number) {
                if *number < minimum {
                    return Err(Violation {
                        path: path.to_string(),
                        expected: format!("at least {minimum}"),
                        found: number.to_string(),
                    });
                }
            }
            if let Some(maximum) = schema.get("maximum").and_then(Json::as_number) {
                if *number > maximum {
                    return Err(Violation {
                        path: path.to_string(),
                        expected: format!("at most {maximum}"),
                        found: number.to_string(),
                    });
                }
            }
        }
        Json::Null | Json::Bool(_) | Json::String(_) => {}
    }
    Ok(())
}

fn field(path: &str, key: &str) -> String {
    format!("{path}.{key}")
}

fn violation(path: &str, expected: String, value: &Json) -> Violation {
    Violation {
        path: path.to_string(),
        expected,
        found: describe(value),
    }
}

fn describe(value: &Json) -> String {
    match value {
        Json::Null => "null".to_string(),
        Json::Bool(_) => "a boolean".to_string(),
        Json::Number(_) => "a number".to_string(),
        Json::String(_) => "a string".to_string(),
        Json::Array(_) => "an array".to_string(),
        Json::Object(_) => "an object".to_string(),
    }
}

fn has_type(value: &Json, kind: &str) -> bool {
    match kind {
        "object" => matches!(value, Json::Object(_)),
        "array" => matches!(value, Json::Array(_)),
        "string" => matches!(value, Json::String(_)),
        "number" => matches!(value, Json::Number(_)),
        "integer" => match value {
            Json::Number(number) => number.fract() == 0.0,
            _ => false,
        },
        "boolean" => matches!(value, Json::Bool(_)),
        "null" => matches!(value, Json::Null),
        _ => true,
    }
}

fn same(left: &Json, right: &Json) -> bool {
    match (left, right) {
        (Json::Number(a), Json::Number(b)) => a == b,
        (Json::String(a), Json::String(b)) => a == b,
        (Json::Bool(a), Json::Bool(b)) => a == b,
        (Json::Null, Json::Null) => true,
        _ => false,
    }
}

/// Resolves a `#/$defs/name` reference against the schema root.
fn resolve<'a>(root: &'a Json, reference: &str) -> Option<&'a Json> {
    let name = reference.strip_prefix("#/$defs/")?;
    root.get("$defs").and_then(|defs| defs.get(name))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::json;

    fn document(text: &str) -> Json {
        json::parse(text).expect("valid JSON")
    }

    #[test]
    fn a_wrong_root_type_is_reported_at_the_root() {
        let violation =
            validate_model(&document("[]"), Mode::Types).expect_err("an array is not a document");
        assert_eq!(violation.path, "$");
        assert_eq!(violation.expected, "object");
        assert_eq!(violation.found, "an array");
    }

    #[test]
    fn a_wrong_collection_type_names_the_collection() {
        let text = r#"{"schemaVersion": 1, "nodes": 5}"#;
        let violation =
            validate_model(&document(text), Mode::Types).expect_err("nodes is not a number");
        assert_eq!(violation.path, "$.nodes");
        assert_eq!(violation.expected, "array");
    }

    #[test]
    fn a_wrong_nested_type_names_the_element() {
        let text = r#"{"schemaVersion": 1, "nodes": [{"id": 1, "x": "far", "y": 0, "z": 0}]}"#;
        let violation = validate_model(&document(text), Mode::Types).expect_err("x is a string");
        assert_eq!(violation.path, "$.nodes[0].x");
        assert_eq!(violation.expected, "number");
        assert_eq!(violation.found, "a string");
    }

    #[test]
    fn a_bad_enum_value_is_reported_with_the_allowed_set() {
        let text = r#"{"schemaVersion": 1, "members": [{"id": 1, "start": 1, "end": 2, "section": 3, "rotation": 0, "kind": "beam"}]}"#;
        let violation = validate_model(&document(text), Mode::Types).expect_err("not a kind");
        assert_eq!(violation.path, "$.members[0].kind");
        assert!(violation.expected.contains("frame"), "{violation}");
    }

    #[test]
    fn a_missing_required_field_is_a_strict_mode_finding() {
        let text = r#"{"schemaVersion": 1}"#;
        assert!(validate_model(&document(text), Mode::Types).is_ok());
        let violation =
            validate_model(&document(text), Mode::Strict).expect_err("nodes is required");
        assert_eq!(violation.path, "$.nodes");
        assert_eq!(violation.expected, "a required field");
    }

    #[test]
    fn an_unknown_field_is_only_a_finding_in_strict_mode() {
        let text = r#"{"schemaVersion": 1, "unexpected": true}"#;
        assert!(validate_model(&document(text), Mode::Types).is_ok());
        let violation =
            validate_model(&document(text), Mode::Strict).expect_err("not in the schema");
        assert_eq!(violation.path, "$.unexpected");
    }

    #[test]
    fn the_bundled_schema_accepts_the_example_documents() {
        // The examples are documents the reader accepts, so the schema has to
        // accept them too, or one of the two is wrong.
        for text in [
            include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/../../examples/model-v1-minimal.json"
            )),
            include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/../../examples/model-v0-legacy.json"
            )),
        ] {
            let value = json::parse(text).expect("a valid example");
            // The legacy example predates the version field, so only the types
            // are checked for both.
            if let Err(violation) = validate_model(&value, Mode::Types) {
                panic!("{violation}");
            }
        }
    }
}
