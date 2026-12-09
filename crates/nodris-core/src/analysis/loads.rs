//! The load plan: one combination expanded into the loads an analysis applies.
//!
//! A combination is a set of case factors. Expanding it means walking the
//! loads of every factored case once and scaling them, so the analysis never
//! has to know which case a force came from.
//!
//! Applied nodal loads and equivalent distributed loads are kept apart on
//! purpose. A reaction is what a support carries beyond the load applied
//! directly to it, so reaction recovery subtracts the applied nodal loads and
//! nothing else; a consistent equivalent of a distributed load is already in
//! equilibrium with that load and subtracting it too would count it twice.
//!
//! Member, area and patch loads are expanded here but not yet turned into
//! equations: their consistent nodal equivalents arrive with the equivalent
//! load path, and until then [`LoadPlan::right_hand_side`] refuses them rather
//! than dropping them.

use crate::analysis::ElementSet;
use crate::math::Real;
use crate::model::{AreaId, CombinationId, Load, LoadCaseId, MemberId, Model, NodeId, PatchId};

/// Why a combination could not be expanded into a load plan.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum LoadError {
    /// The combination is not in the model.
    UnknownCombination {
        /// The combination asked for.
        combination: CombinationId,
    },
    /// A factor names a case that is not in the model.
    UnknownCase {
        /// The missing case.
        case: LoadCaseId,
    },
    /// A nodal load names a node that is not in the model.
    MissingNode {
        /// The missing node.
        node: NodeId,
    },
    /// A nodal load lands on a tied degree of freedom, which has no equation
    /// of its own yet.
    TiedDof {
        /// The node carrying the load.
        node: NodeId,
    },
    /// The plan holds distributed loads that are not yet turned into
    /// consistent nodal equivalents.
    DistributedLoadsNotAssembled,
    /// A factored case asks for self-weight, which is not yet computed.
    SelfWeightNotAssembled,
}

impl std::fmt::Display for LoadError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::UnknownCombination { combination } => {
                write!(f, "combination {} is not in the model", combination.get())
            }
            Self::UnknownCase { case } => {
                write!(f, "a combination factor names unknown case {}", case.get())
            }
            Self::MissingNode { node } => {
                write!(f, "a nodal load references unknown node {}", node.get())
            }
            Self::TiedDof { node } => write!(
                f,
                "a nodal load lands on tied node {}, whose load is not yet projected onto its masters",
                node.get()
            ),
            Self::DistributedLoadsNotAssembled => write!(
                f,
                "the plan holds member, area or patch loads, which have no consistent nodal equivalent yet"
            ),
            Self::SelfWeightNotAssembled => write!(
                f,
                "a factored case asks for self-weight, which is not yet computed"
            ),
        }
    }
}

impl std::error::Error for LoadError {}

/// A nodal load summed over the combination, in global components.
#[derive(Clone, Copy, Debug, PartialEq)]
struct NodalEntry {
    node: NodeId,
    force: [Real; 3],
    moment: [Real; 3],
}

/// One combination, expanded into the loads an analysis applies.
#[derive(Clone, Debug, Default)]
pub struct LoadPlan {
    applied: Vec<NodalEntry>,
    members: Vec<MemberId>,
    areas: Vec<(AreaId, Real)>,
    patches: Vec<(PatchId, Real)>,
    self_weight: Vec<LoadCaseId>,
}

impl LoadPlan {
    /// Expands a combination into its scaled loads.
    pub fn build(model: &Model, combination: CombinationId) -> Result<Self, LoadError> {
        let index = model.index();
        let position = index
            .combination(combination)
            .ok_or(LoadError::UnknownCombination { combination })?;
        let combination = &model.combinations()[position];

        let mut plan = Self::default();
        for &(case, factor) in &combination.factors {
            let case_position = index
                .load_case(case)
                .ok_or(LoadError::UnknownCase { case })?;
            if model.load_cases()[case_position].self_weight {
                plan.self_weight.push(case);
            }
            for load in model.loads().iter().filter(|load| load.case() == case) {
                plan.add(load, factor);
            }
        }
        Ok(plan)
    }

    fn add(&mut self, load: &Load, factor: Real) {
        match load {
            Load::Nodal { load, .. } => {
                let force = scaled(load.force, factor);
                let moment = scaled(load.moment, factor);
                match self
                    .applied
                    .iter_mut()
                    .find(|entry| entry.node == load.node)
                {
                    Some(entry) => {
                        entry.force = sum(entry.force, force);
                        entry.moment = sum(entry.moment, moment);
                    }
                    None => self.applied.push(NodalEntry {
                        node: load.node,
                        force,
                        moment,
                    }),
                }
            }
            Load::Member { load, .. } => {
                if !self.members.contains(&load.member) {
                    self.members.push(load.member);
                }
            }
            Load::Area { load, .. } => {
                self.areas.push((load.area, load.pressure * factor));
            }
            Load::Patch { load, .. } => {
                self.patches.push((load.patch, load.pressure * factor));
            }
        }
    }

    /// The applied nodal loads, one entry per node, in global components.
    pub fn applied(&self) -> impl Iterator<Item = (NodeId, [Real; 3], [Real; 3])> + '_ {
        self.applied
            .iter()
            .map(|entry| (entry.node, entry.force, entry.moment))
    }

    /// True when the plan carries no load at all.
    pub fn is_empty(&self) -> bool {
        self.applied.is_empty()
            && self.members.is_empty()
            && self.areas.is_empty()
            && self.patches.is_empty()
            && self.self_weight.is_empty()
    }

    /// The right-hand side over global degrees of freedom.
    ///
    /// Only the applied nodal loads reach it so far. Distributed loads and
    /// self-weight are refused instead of being dropped, and a nodal load on a
    /// tied degree of freedom is refused until its projection onto the masters
    /// exists.
    pub fn right_hand_side(&self, model: &Model, set: &ElementSet) -> Result<Vec<Real>, LoadError> {
        if !self.members.is_empty() || !self.areas.is_empty() || !self.patches.is_empty() {
            return Err(LoadError::DistributedLoadsNotAssembled);
        }
        if !self.self_weight.is_empty() {
            return Err(LoadError::SelfWeightNotAssembled);
        }

        let index = model.index();
        let mut right_hand_side = vec![0.0; set.dof_count()];
        for entry in &self.applied {
            let position = index
                .node(entry.node)
                .ok_or(LoadError::MissingNode { node: entry.node })?;
            let dofs = crate::element::node_dofs(position);
            if dofs.iter().any(|dof| set.ties().is_tied(*dof)) {
                return Err(LoadError::TiedDof { node: entry.node });
            }
            let components: [Real; 6] = [
                entry.force[0],
                entry.force[1],
                entry.force[2],
                entry.moment[0],
                entry.moment[1],
                entry.moment[2],
            ];
            for (value, dof) in components.iter().zip(dofs) {
                right_hand_side[dof] += value;
            }
        }
        Ok(right_hand_side)
    }
}

fn scaled(values: [Real; 3], factor: Real) -> [Real; 3] {
    [values[0] * factor, values[1] * factor, values[2] * factor]
}

fn sum(first: [Real; 3], second: [Real; 3]) -> [Real; 3] {
    [
        first[0] + second[0],
        first[1] + second[1],
        first[2] + second[2],
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{
        Combination, LoadCase, Material, MaterialId, Member, MemberLoad, Node, NodeId, Section,
        SectionId,
    };

    fn material() -> Material {
        Material::from_mpa(MaterialId::new(1), "S355", 7850.0, 210_000.0, 0.3)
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

    /// Two nodes, two cases and a combination of both.
    fn two_case_model() -> Model {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section()).unwrap();
        for (id, x) in [(1, 0.0), (2, 1.0)] {
            model
                .add_node(Node::new(NodeId::new(id), x, 0.0, 0.0))
                .unwrap();
        }
        model
            .add_load_case(LoadCase::new(LoadCaseId::new(3), "DEAD"))
            .unwrap();
        model
            .add_load_case(LoadCase::new(LoadCaseId::new(4), "LIVE"))
            .unwrap();
        model
            .add_load(crate::model::Load::Nodal {
                case: LoadCaseId::new(3),
                load: crate::model::NodalLoad::new(NodeId::new(2), [0.0, 0.0, -10.0], [0.0; 3]),
            })
            .unwrap();
        model
            .add_load(crate::model::Load::Nodal {
                case: LoadCaseId::new(4),
                load: crate::model::NodalLoad::new(NodeId::new(2), [0.0, 0.0, -4.0], [0.0; 3]),
            })
            .unwrap();
        model
            .add_combination(Combination::new(
                CombinationId::new(5),
                "ULS",
                vec![(LoadCaseId::new(3), 1.35), (LoadCaseId::new(4), 1.5)],
            ))
            .unwrap();
        model
    }

    fn plan(model: &Model) -> LoadPlan {
        LoadPlan::build(model, CombinationId::new(5)).expect("a valid combination")
    }

    #[test]
    fn a_combination_with_two_cases_sums_correctly() {
        let model = two_case_model();
        let plan = plan(&model);
        let applied: Vec<_> = plan.applied().collect();
        assert_eq!(applied.len(), 1);
        let (node, force, moment) = applied[0];
        assert_eq!(node, NodeId::new(2));
        // 1.35 · 10 + 1.5 · 4 = 19.5 downwards.
        assert!((force[2] + 19.5).abs() < 1.0e-12, "{force:?}");
        assert_eq!(moment, [0.0; 3]);
    }

    #[test]
    fn the_right_hand_side_carries_the_scaled_load() {
        let model = two_case_model();
        let plan = plan(&model);
        let set = ElementSet::build(&model).expect("two nodes and no elements is valid");
        let right_hand_side = plan
            .right_hand_side(&model, &set)
            .expect("nodal loads reach the equations");
        assert_eq!(right_hand_side.len(), 12);
        // Node 2 is the second node, so its transverse translation is dof 8.
        assert!(
            (right_hand_side[8] + 19.5).abs() < 1.0e-12,
            "{right_hand_side:?}"
        );
        let total: Real = right_hand_side.iter().sum();
        assert!((total + 19.5).abs() < 1.0e-12, "{right_hand_side:?}");
    }

    #[test]
    fn a_combination_factor_must_name_a_known_case() {
        // The model refuses the bad factor before a plan can see it, so the
        // plan's own check guards a model that arrived by another path.
        let mut model = two_case_model();
        assert!(matches!(
            model.add_combination(Combination::new(
                CombinationId::new(6),
                "BAD",
                vec![(LoadCaseId::new(99), 1.0)],
            )),
            Err(crate::model::ModelError::UnknownCombinationCase { .. })
        ));
    }

    #[test]
    fn an_unknown_combination_is_refused() {
        let model = two_case_model();
        assert_eq!(
            LoadPlan::build(&model, CombinationId::new(99)).err(),
            Some(LoadError::UnknownCombination {
                combination: CombinationId::new(99),
            })
        );
    }

    #[test]
    fn a_member_load_is_refused_rather_than_dropped() {
        let mut model = two_case_model();
        model
            .add_member(Member::new(
                crate::model::MemberId::new(7),
                NodeId::new(1),
                NodeId::new(2),
                SectionId::new(2),
                0.0,
                crate::model::ElementKind::Frame,
            ))
            .unwrap();
        model
            .add_load(crate::model::Load::Member {
                case: LoadCaseId::new(3),
                load: MemberLoad::new(crate::model::MemberId::new(7), [0.0, 0.0, -1.0], [0.0; 3]),
            })
            .unwrap();
        let plan = plan(&model);
        let set = ElementSet::build(&model).expect("a valid frame");
        assert_eq!(
            plan.right_hand_side(&model, &set).err(),
            Some(LoadError::DistributedLoadsNotAssembled)
        );
    }

    #[test]
    fn self_weight_is_refused_rather_than_dropped() {
        let mut model = two_case_model();
        model
            .add_load_case(LoadCase::new(LoadCaseId::new(8), "SW").with_self_weight())
            .unwrap();
        model
            .add_combination(Combination::new(
                CombinationId::new(9),
                "SW",
                vec![(LoadCaseId::new(8), 1.0)],
            ))
            .unwrap();
        let plan = LoadPlan::build(&model, CombinationId::new(9)).expect("a valid combination");
        let set = ElementSet::build(&model).expect("two nodes is valid");
        assert_eq!(
            plan.right_hand_side(&model, &set).err(),
            Some(LoadError::SelfWeightNotAssembled)
        );
    }
}
