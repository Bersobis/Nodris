//! Fingerprints of a model and of a result.
//!
//! A baseline is only useful if it can tell two kinds of drift apart: the model
//! changed, or the solver changed. One hash over both answers neither question.
//! So the model is hashed from its canonical text and the result from its own
//! numbers, and a report can say which of the two moved.
//!
//! The hash is FNV-1a over the canonical bytes: not cryptographic, and not
//! meant to be. It answers "is this the same?" — a collision would have to be
//! engineered, and a deliberate edit to the model is what the check is for.

use std::fmt;

use nodris_core::math::Real;

use crate::interchange::{write_model_document, InterchangeError, ModelDocument};
use crate::json::{self, Json};

/// A 64-bit fingerprint, printed as sixteen hex digits.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fingerprint(u64);

impl Fingerprint {
    /// Fingerprints text by its canonical bytes.
    pub fn of_text(text: &str) -> Self {
        Self(fnv1a(text.as_bytes()))
    }

    /// Fingerprints a JSON tree by its canonical compact form.
    ///
    /// The compact form sorts keys and normalises numbers, so two trees with the
    /// same content give the same fingerprint however they were built.
    pub fn of_json(value: &Json) -> Self {
        Self::of_text(&value.write_compact())
    }

    /// Fingerprints a result vector.
    ///
    /// The length is hashed with the numbers, so a shorter answer cannot match a
    /// longer one that starts the same way.
    pub fn of_values(values: &[Real]) -> Self {
        let mut text = format!("{}:", values.len());
        for value in values {
            text.push_str(&format!("{:?},", value.to_bits()));
        }
        Self::of_text(&text)
    }

    /// The raw value.
    pub fn value(self) -> u64 {
        self.0
    }

    /// Sixteen lowercase hex digits.
    pub fn to_hex(self) -> String {
        format!("{:016x}", self.0)
    }

    /// Parses a fingerprint back from its hex form.
    pub fn from_hex(text: &str) -> Option<Self> {
        let text = text.trim();
        if text.len() != 16 {
            return None;
        }
        u64::from_str_radix(text, 16).ok().map(Self)
    }
}

impl fmt::Display for Fingerprint {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:016x}", self.0)
    }
}

/// The fingerprint of a document's canonical form.
///
/// The modeling section is part of the model: a document whose generator changed
/// but whose current geometry did not is a different document, and the
/// fingerprint says so.
pub fn model_fingerprint(document: &ModelDocument) -> Result<Fingerprint, InterchangeError> {
    let text = write_model_document(document)?;
    Ok(Fingerprint::of_text(&text))
}

/// The fingerprint of a result vector.
pub fn result_fingerprint(values: &[Real]) -> Fingerprint {
    Fingerprint::of_values(values)
}

/// FNV-1a, 64-bit.
fn fnv1a(bytes: &[u8]) -> u64 {
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    for byte in bytes {
        hash ^= u64::from(*byte);
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
    hash
}

/// A fingerprint of a document read from text, without rebuilding it.
pub fn text_fingerprint(text: &str) -> Fingerprint {
    match json::parse(text) {
        Ok(value) => Fingerprint::of_json(&value),
        // Text that does not parse is still fingerprinted, so a broken file has
        // an identity rather than an error where a hash should be.
        Err(_) => Fingerprint::of_text(text),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::interchange::{read_model_document, ImportMode, SCHEMA_VERSION};
    use nodris_core::model::{Material, MaterialId, Model, Node, NodeId};

    fn document(x: Real) -> ModelDocument {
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
            .add_node(Node::new(NodeId::new(1), x, 0.0, 0.0))
            .expect("a fresh node");
        ModelDocument {
            model,
            schema_version: SCHEMA_VERSION,
            modeling: None,
            unknown_root: Default::default(),
        }
    }

    #[test]
    fn a_fingerprint_is_stable_across_runs() {
        let first = model_fingerprint(&document(1.0)).expect("a writable document");
        let second = model_fingerprint(&document(1.0)).expect("a writable document");
        assert_eq!(first, second);
        assert_eq!(first.to_hex().len(), 16);
    }

    #[test]
    fn one_edit_changes_the_fingerprint() {
        let first = model_fingerprint(&document(1.0)).expect("a writable document");
        let moved = model_fingerprint(&document(1.5)).expect("a writable document");
        assert_ne!(first, moved);
    }

    #[test]
    fn the_same_content_written_differently_has_the_same_fingerprint() {
        let text = write_model_document(&document(1.0)).expect("a writable document");
        let read = read_model_document(&text, ImportMode::Strict).expect("a v1 document");
        let again = model_fingerprint(&read.document).expect("a writable document");
        assert_eq!(model_fingerprint(&document(1.0)).unwrap(), again);
    }

    #[test]
    fn a_result_fingerprint_follows_the_numbers() {
        let first = result_fingerprint(&[1.0, 2.0, 3.0]);
        assert_eq!(first, result_fingerprint(&[1.0, 2.0, 3.0]));
        assert_ne!(first, result_fingerprint(&[1.0, 2.0, 3.5]));
        // A prefix is not the same answer.
        assert_ne!(first, result_fingerprint(&[1.0, 2.0]));
    }

    #[test]
    fn the_model_and_the_result_are_hashed_independently() {
        let model = model_fingerprint(&document(1.0)).expect("a writable document");
        let result = result_fingerprint(&[1.0, 2.0]);
        // The two namespaces are separate: a model hash cannot collide with a
        // result hash by accident of the same numbers.
        assert_ne!(model.to_hex(), result.to_hex());
    }

    #[test]
    fn a_fingerprint_round_trips_through_its_hex_form() {
        let fingerprint = result_fingerprint(&[0.5, -1.25]);
        let text = fingerprint.to_hex();
        assert_eq!(Fingerprint::from_hex(&text), Some(fingerprint));
        assert_eq!(Fingerprint::from_hex("nonsense"), None);
        assert_eq!(Fingerprint::from_hex("abc"), None);
        assert_eq!(fingerprint.to_string(), text);
    }

    #[test]
    fn a_document_that_does_not_parse_still_has_an_identity() {
        let broken = "{ not json";
        let first = text_fingerprint(broken);
        assert_eq!(first, text_fingerprint(broken));
        assert_ne!(first, text_fingerprint("{ not json either"));
    }
}
