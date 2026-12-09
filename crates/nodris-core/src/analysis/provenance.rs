//! Provenance: what produced a result.
//!
//! A number without its method is not auditable. A deflection from a linear
//! solve and one from a P-Delta iteration look identical in a table, and a
//! buckling factor is an elastic eigenvalue that means nothing without the
//! reference load it was measured against. The tag travels with the result
//! rather than in a log line, so a report, a CSV column and a saved file can
//! all say what they are.
//!
//! The fingerprints identify the model and the answer. They are not
//! cryptographic: they are there to answer "is this the same model?" and "is
//! this the same result?" without comparing every number.

use crate::math::Real;
use crate::model::Model;

/// How a result was produced.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    /// One elastic solve.
    Linear,
    /// Elastic solve followed by a second-order iteration.
    PDelta,
    /// Elastic eigenvalue problem for the load factor.
    Buckling,
    /// Elastic eigenvalue problem for the natural frequencies.
    Modal,
}

impl Method {
    /// Every method, in the order a picker should list them.
    pub const ALL: [Self; 4] = [Self::Linear, Self::PDelta, Self::Buckling, Self::Modal];

    /// The name shown next to a result.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Linear => "linear",
            Self::PDelta => "p-delta",
            Self::Buckling => "linear buckling",
            Self::Modal => "modal",
        }
    }
}

/// The tag that travels with a result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Provenance {
    solver: &'static str,
    method: Method,
    modes: Option<usize>,
    model: u64,
    result: u64,
}

impl Provenance {
    /// The name of this solver, written into every tag.
    pub const SOLVER: &'static str = "nodris";

    /// Tags a result produced by `method` from `model`.
    ///
    /// `result` is the numeric answer: displacements for a static or
    /// second-order solve, the factors for a buckling run. Its fingerprint is
    /// over those numbers, not over the model again.
    pub fn for_method(method: Method, model: &Model, result: &[Real]) -> Self {
        Self {
            solver: Self::SOLVER,
            method,
            modes: None,
            model: fingerprint_model(model),
            result: fingerprint_values(result),
        }
    }

    /// Records how many modes or factors the result holds.
    pub fn with_modes(mut self, modes: usize) -> Self {
        self.modes = Some(modes);
        self
    }

    /// The solver that produced the result.
    pub fn solver(&self) -> &'static str {
        self.solver
    }

    /// How it was produced.
    pub fn method(&self) -> Method {
        self.method
    }

    /// How many modes or factors the result holds, when that applies.
    pub fn modes(&self) -> Option<usize> {
        self.modes
    }

    /// Fingerprint of the model the result came from.
    pub fn model_fingerprint(&self) -> u64 {
        self.model
    }

    /// Fingerprint of the result itself.
    pub fn result_fingerprint(&self) -> u64 {
        self.result
    }

    /// One line, in the form a report header or a CSV comment prints.
    pub fn render(&self) -> String {
        let modes = match self.modes {
            Some(count) => format!(", {count} mode(s)"),
            None => String::new(),
        };
        format!(
            "{} {} (model {:016x}, result {:016x}{modes})",
            self.solver,
            self.method.as_str(),
            self.model,
            self.result
        )
    }
}

/// FNV-1a over the model's identity: ids and coordinates.
///
/// Deliberately not every field: a fingerprint that changes when a label is
/// renamed would be useless for asking "is this the same structure?".
fn fingerprint_model(model: &Model) -> u64 {
    let mut hash = FNV_OFFSET;
    for node in model.nodes() {
        hash = mix(hash, node.id.get() as u64);
        for value in [node.x, node.y, node.z] {
            hash = mix(hash, value.to_bits());
        }
    }
    for member in model.members() {
        hash = mix(hash, member.id.get() as u64);
        hash = mix(hash, member.section.get() as u64);
        hash = mix(hash, member.kind as u64);
    }
    for section in model.sections() {
        hash = mix(hash, section.id.get() as u64);
        hash = mix(hash, section.area.to_bits());
        hash = mix(hash, section.inertia_y.to_bits());
        hash = mix(hash, section.inertia_z.to_bits());
    }
    for material in model.materials() {
        hash = mix(hash, material.id.get() as u64);
        hash = mix(hash, material.elastic_modulus.to_bits());
        hash = mix(hash, material.poisson_ratio.to_bits());
    }
    for patch in model.patches() {
        hash = mix(hash, patch.id.get() as u64);
        hash = mix(hash, patch.thickness.to_bits());
    }
    hash
}

/// FNV-1a over a result vector.
fn fingerprint_values(values: &[Real]) -> u64 {
    let mut hash = FNV_OFFSET;
    hash = mix(hash, values.len() as u64);
    for value in values {
        hash = mix(hash, value.to_bits());
    }
    hash
}

/// Offset basis of FNV-1a, 64-bit.
const FNV_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;

/// Prime of FNV-1a, 64-bit.
const FNV_PRIME: u64 = 0x0000_0100_0000_01b3;

/// FNV-1a over the eight bytes of a value.
fn mix(mut hash: u64, value: u64) -> u64 {
    for byte in value.to_le_bytes() {
        hash ^= u64::from(byte);
        hash = hash.wrapping_mul(FNV_PRIME);
    }
    hash
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{
        ElementKind, Material, MaterialId, Member, MemberId, Node, NodeId, Section, SectionId,
    };

    fn model(x: Real) -> Model {
        let mut model = Model::new();
        model
            .add_material(Material::from_mpa(
                MaterialId::new(1),
                "S355",
                7850.0,
                210_000.0,
                0.3,
            ))
            .unwrap();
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
            .unwrap();
        model
            .add_node(Node::new(NodeId::new(1), 0.0, 0.0, 0.0))
            .unwrap();
        model
            .add_node(Node::new(NodeId::new(2), x, 0.0, 0.0))
            .unwrap();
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
        model
    }

    #[test]
    fn every_method_has_its_own_tag() {
        let mut seen = Vec::new();
        for method in Method::ALL {
            let tag = Provenance::for_method(method, &model(1.0), &[0.0]);
            assert_eq!(tag.solver(), Provenance::SOLVER);
            assert_eq!(tag.method(), method);
            assert!(tag.render().contains(method.as_str()));
            seen.push(tag.method());
        }
        seen.dedup();
        assert_eq!(seen.len(), Method::ALL.len());
    }

    #[test]
    fn the_model_fingerprint_follows_the_geometry() {
        let first = Provenance::for_method(Method::Linear, &model(1.0), &[0.0]);
        let same = Provenance::for_method(Method::Linear, &model(1.0), &[0.0]);
        let moved = Provenance::for_method(Method::Linear, &model(2.0), &[0.0]);
        assert_eq!(first.model_fingerprint(), same.model_fingerprint());
        assert_ne!(first.model_fingerprint(), moved.model_fingerprint());
    }

    #[test]
    fn the_result_fingerprint_follows_the_numbers() {
        let first = Provenance::for_method(Method::Linear, &model(1.0), &[1.0, 2.0]);
        let same = Provenance::for_method(Method::Linear, &model(1.0), &[1.0, 2.0]);
        let changed = Provenance::for_method(Method::Linear, &model(1.0), &[1.0, 2.5]);
        assert_eq!(first.result_fingerprint(), same.result_fingerprint());
        assert_ne!(first.result_fingerprint(), changed.result_fingerprint());
    }

    #[test]
    fn modes_are_recorded_when_they_apply() {
        let tag =
            Provenance::for_method(Method::Buckling, &model(1.0), &[12.0, 108.0]).with_modes(2);
        assert_eq!(tag.modes(), Some(2));
        assert!(tag.render().contains("2 mode(s)"));
        assert_eq!(
            Provenance::for_method(Method::Linear, &model(1.0), &[0.0]).modes(),
            None
        );
    }
}
