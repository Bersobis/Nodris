//! Comparing two models by object rather than by text.
//!
//! A JSON diff of two documents is unreadable: one moved node rewrites the
//! object around it and a reviewer has to reconstruct what happened. This module
//! compares the models object by object, keyed by kind and id, and reports what
//! was added, removed or changed — which is what a review actually asks.
//!
//! The order is fixed: kinds in a documented sequence, ids ascending within a
//! kind. Two runs over the same pair produce the same list, so the output can be
//! diffed, asserted on and shown in a panel.

use std::collections::BTreeMap;

use nodris_core::model::{Model, ObjectKind};

/// What happened to one object.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChangeKind {
    /// The object is in the right-hand model and not the left.
    Added,
    /// The object is in the left-hand model and not the right.
    Removed,
    /// The object is in both, with different content.
    Changed,
}

impl ChangeKind {
    /// The name used in a report.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Added => "added",
            Self::Removed => "removed",
            Self::Changed => "changed",
        }
    }
}

/// One difference between two models.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Change {
    /// What kind of object.
    pub kind: ObjectKind,
    /// Its id.
    pub id: u32,
    /// What happened to it.
    pub change: ChangeKind,
}

impl std::fmt::Display for Change {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} {}: {}",
            self.kind.as_str(),
            self.id,
            self.change.as_str()
        )
    }
}

/// Compares two models and lists their differences, deterministically.
pub fn compare(left: &Model, right: &Model) -> Vec<Change> {
    let mut changes = Vec::new();

    diff(
        ObjectKind::Node,
        left.nodes(),
        right.nodes(),
        |node| node.id.get(),
        &mut changes,
    );
    diff(
        ObjectKind::Material,
        left.materials(),
        right.materials(),
        |material| material.id.get(),
        &mut changes,
    );
    diff(
        ObjectKind::Section,
        left.sections(),
        right.sections(),
        |section| section.id.get(),
        &mut changes,
    );
    diff(
        ObjectKind::Member,
        left.members(),
        right.members(),
        |member| member.id.get(),
        &mut changes,
    );
    diff(
        ObjectKind::Area,
        left.areas(),
        right.areas(),
        |area| area.id.get(),
        &mut changes,
    );
    diff(
        ObjectKind::Patch,
        left.patches(),
        right.patches(),
        |patch| patch.id.get(),
        &mut changes,
    );
    diff(
        ObjectKind::LoadCase,
        left.load_cases(),
        right.load_cases(),
        |case| case.id.get(),
        &mut changes,
    );
    diff(
        ObjectKind::Combination,
        left.combinations(),
        right.combinations(),
        |combination| combination.id.get(),
        &mut changes,
    );
    diff(
        ObjectKind::SupportDefinition,
        left.support_definitions(),
        right.support_definitions(),
        |definition| definition.id.get(),
        &mut changes,
    );
    diff(
        ObjectKind::PatchTie,
        left.patch_ties(),
        right.patch_ties(),
        |tie| tie.id.get(),
        &mut changes,
    );

    changes
}

/// Diffs one collection, in id order.
fn diff<T: PartialEq>(
    kind: ObjectKind,
    left: &[T],
    right: &[T],
    id: impl Fn(&T) -> u32,
    changes: &mut Vec<Change>,
) {
    let before: BTreeMap<u32, &T> = left.iter().map(|item| (id(item), item)).collect();
    let after: BTreeMap<u32, &T> = right.iter().map(|item| (id(item), item)).collect();

    for (object, item) in &before {
        match after.get(object) {
            None => changes.push(Change {
                kind,
                id: *object,
                change: ChangeKind::Removed,
            }),
            Some(other) if other != item => changes.push(Change {
                kind,
                id: *object,
                change: ChangeKind::Changed,
            }),
            Some(_) => {}
        }
    }
    for object in after.keys() {
        if !before.contains_key(object) {
            changes.push(Change {
                kind,
                id: *object,
                change: ChangeKind::Added,
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use nodris_core::math::Real;
    use nodris_core::model::{
        ElementKind, Material, MaterialId, Member, MemberId, Node, NodeId, Section, SectionId,
    };

    /// The same small model, with node 2 at `x`.
    fn model_at(x: Real) -> Model {
        let model = model();
        let mut moved = Model::new();
        for material in model.materials() {
            moved.add_material(material.clone()).unwrap();
        }
        for section in model.sections() {
            moved.add_section(section.clone()).unwrap();
        }
        for (position, node) in model.nodes().iter().enumerate() {
            let node = if position == 1 {
                Node::new(node.id, x, node.y, node.z)
            } else {
                *node
            };
            moved.add_node(node).unwrap();
        }
        for member in model.members() {
            moved.add_member(*member).unwrap();
        }
        moved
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
            .add_node(Node::new(NodeId::new(2), 4.0, 0.0, 0.0))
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
    fn the_same_model_has_no_differences() {
        assert!(compare(&model(), &model()).is_empty());
    }

    #[test]
    fn a_one_node_move_is_exactly_one_change() {
        // Node 2 moves from 4 m to 5 m. The member references it by id, so it
        // does not change.
        let changes = compare(&model(), &model_at(5.0));
        assert_eq!(changes.len(), 1, "{changes:?}");
        assert_eq!(
            changes[0],
            Change {
                kind: ObjectKind::Node,
                id: 2,
                change: ChangeKind::Changed,
            }
        );
    }

    #[test]
    fn an_added_object_is_reported_once() {
        let before = model();
        let mut after = model();
        after
            .add_node(Node::new(NodeId::new(9), 8.0, 0.0, 0.0))
            .unwrap();

        let changes = compare(&before, &after);
        assert_eq!(changes.len(), 1, "{changes:?}");
        assert_eq!(changes[0].change, ChangeKind::Added);
        assert_eq!(changes[0].id, 9);
    }

    #[test]
    fn a_removed_object_is_reported_once() {
        let mut before = model();
        before
            .add_node(Node::new(NodeId::new(9), 8.0, 0.0, 0.0))
            .unwrap();
        let after = model();

        let changes = compare(&before, &after);
        assert_eq!(changes.len(), 1, "{changes:?}");
        assert_eq!(changes[0].change, ChangeKind::Removed);
    }

    #[test]
    fn the_output_is_deterministic_and_ordered() {
        let before = model();
        let mut after = model_at(5.0);
        after
            .add_node(Node::new(NodeId::new(9), 8.0, 0.0, 0.0))
            .unwrap();

        let first = compare(&before, &after);
        let second = compare(&before, &after);
        assert_eq!(first, second);
        // Changed node 2 comes before added node 9.
        assert_eq!(first[0].id, 2);
        assert_eq!(first[0].change, ChangeKind::Changed);
        assert_eq!(first[1].id, 9);
        assert_eq!(first[1].change, ChangeKind::Added);
    }

    #[test]
    fn a_change_renders_as_one_line() {
        let change = Change {
            kind: ObjectKind::Member,
            id: 5,
            change: ChangeKind::Removed,
        };
        assert_eq!(change.to_string(), "member 5: removed");
        assert_eq!(ChangeKind::Added.as_str(), "added");
    }
}
