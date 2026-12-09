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
//! Member, area and patch loads reach the equations through the element's own
//! equivalent-load hook, which turns a uniform load into the nodal forces a
//! consistent load vector requires. A load with no equivalent yet — a moment
//! per unit length, self-weight — is refused rather than dropped.

use crate::analysis::ElementSet;
use crate::math::{Real, Vec3};
use crate::model::{
    AreaId, CombinationId, Load, LoadCaseId, MemberId, Model, NodeId, ObjectKind, ObjectRef,
    PatchId,
};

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
    /// A member load carries a moment per unit length, which the element's
    /// equivalent-load hook does not take.
    MemberMoment {
        /// The member carrying it.
        member: MemberId,
    },
    /// A distributed load names an object that produced no element.
    MissingElement {
        /// The object that carries the load.
        owner: ObjectRef,
    },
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
            Self::MemberMoment { member } => write!(
                f,
                "member {} carries a moment per unit length, which has no consistent nodal equivalent yet",
                member.get()
            ),
            Self::MissingElement { owner } => write!(
                f,
                "a load names {} {}, which produced no element",
                owner.kind.as_str(),
                owner.id.unwrap_or(0)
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

/// A member load summed over the combination, in global components per metre.
#[derive(Clone, Copy, Debug, PartialEq)]
struct MemberEntry {
    member: MemberId,
    force: [Real; 3],
    moment: [Real; 3],
}

/// One combination, expanded into the loads an analysis applies.
#[derive(Clone, Debug, Default)]
pub struct LoadPlan {
    applied: Vec<NodalEntry>,
    members: Vec<MemberEntry>,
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
                let force = scaled(load.force, factor);
                let moment = scaled(load.moment, factor);
                match self
                    .members
                    .iter_mut()
                    .find(|entry| entry.member == load.member)
                {
                    Some(entry) => {
                        entry.force = sum(entry.force, force);
                        entry.moment = sum(entry.moment, moment);
                    }
                    None => self.members.push(MemberEntry {
                        member: load.member,
                        force,
                        moment,
                    }),
                }
            }
            Load::Area { load, .. } => {
                let pressure = load.pressure * factor;
                match self.areas.iter_mut().find(|entry| entry.0 == load.area) {
                    Some(entry) => entry.1 += pressure,
                    None => self.areas.push((load.area, pressure)),
                }
            }
            Load::Patch { load, .. } => {
                let pressure = load.pressure * factor;
                match self.patches.iter_mut().find(|entry| entry.0 == load.patch) {
                    Some(entry) => entry.1 += pressure,
                    None => self.patches.push((load.patch, pressure)),
                }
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
    /// Applied nodal loads land on their own degrees of freedom. Member, area
    /// and patch loads go through the element's equivalent-load hook, which
    /// turns a uniform load into the nodal forces a consistent load vector
    /// requires: a simply supported beam carries `w·L/2` at each end and a
    /// moment of `w·L²/12`, not an equal share per node. The global load is
    /// rotated into the element's own axes first, because that is what the hook
    /// takes.
    ///
    /// A load on a tied degree of freedom follows the tie, so nothing is lost
    /// when the tie gives that degree of freedom no equation.
    pub fn right_hand_side(&self, model: &Model, set: &ElementSet) -> Result<Vec<Real>, LoadError> {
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

        let mut consumed_members = vec![false; self.members.len()];
        let mut consumed_areas = vec![false; self.areas.len()];
        let mut consumed_patches = vec![false; self.patches.len()];
        for instance in set.elements() {
            let source = instance.source();
            let Some(global) = self.distributed_on(
                source,
                &mut consumed_members,
                &mut consumed_areas,
                &mut consumed_patches,
            )?
            else {
                continue;
            };
            let element = instance.element();
            // `axes` holds the local axes one per row, so multiplying by it
            // takes a global vector into the element's own axes.
            let local = element.axes().mul_vec(global);
            let equivalent = element.equivalent_load(local);
            // The vector stays indexed by global degree of freedom, restrained
            // ones included: the solver ignores what has no equation, and
            // reaction recovery subtracts these entries from the supports.
            for (value, &dof) in equivalent.iter().zip(element.dofs()) {
                if set.ties().is_tied(dof) {
                    return Err(LoadError::TiedDof {
                        node: model.nodes()[dof / crate::element::DOF_PER_NODE].id,
                    });
                }
                right_hand_side[dof] += value;
            }
        }

        // A load that never reached an element would vanish without a word.
        for (entry, consumed) in self.members.iter().zip(consumed_members) {
            if !consumed {
                return Err(LoadError::MissingElement {
                    owner: ObjectRef::new(ObjectKind::Member, entry.member.get()),
                });
            }
        }
        for (entry, consumed) in self.areas.iter().zip(consumed_areas) {
            if !consumed {
                return Err(LoadError::MissingElement {
                    owner: ObjectRef::new(ObjectKind::Area, entry.0.get()),
                });
            }
        }
        for (entry, consumed) in self.patches.iter().zip(consumed_patches) {
            if !consumed {
                return Err(LoadError::MissingElement {
                    owner: ObjectRef::new(ObjectKind::Patch, entry.0.get()),
                });
            }
        }
        Ok(right_hand_side)
    }

    /// The uniform global load a distributed entry puts on one element.
    fn distributed_on(
        &self,
        source: ObjectRef,
        consumed_members: &mut [bool],
        consumed_areas: &mut [bool],
        consumed_patches: &mut [bool],
    ) -> Result<Option<Vec3>, LoadError> {
        let Some(id) = source.id else {
            return Ok(None);
        };
        match source.kind {
            ObjectKind::Member => {
                let Some(position) = self
                    .members
                    .iter()
                    .position(|entry| entry.member.get() == id)
                else {
                    return Ok(None);
                };
                let entry = self.members[position];
                consumed_members[position] = true;
                if entry.moment != [0.0; 3] {
                    return Err(LoadError::MemberMoment {
                        member: entry.member,
                    });
                }
                Ok(Some(Vec3::new(
                    entry.force[0],
                    entry.force[1],
                    entry.force[2],
                )))
            }
            ObjectKind::Area => {
                let Some(position) = self.areas.iter().position(|entry| entry.0.get() == id) else {
                    return Ok(None);
                };
                consumed_areas[position] = true;
                Ok(Some(Vec3::new(0.0, 0.0, self.areas[position].1)))
            }
            ObjectKind::Patch => {
                let Some(position) = self.patches.iter().position(|entry| entry.0.get() == id)
                else {
                    return Ok(None);
                };
                consumed_patches[position] = true;
                Ok(Some(Vec3::new(0.0, 0.0, self.patches[position].1)))
            }
            _ => Ok(None),
        }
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
        Combination, LoadCase, Material, MaterialId, Member, MemberLoad, Node, NodeId, Restraints,
        Section, SectionId, Support, SupportDefinition, SupportDefinitionId,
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

    /// A simply supported beam along X with a uniform load in global Z.
    fn beam_model(load: MemberLoad) -> Model {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section()).unwrap();
        for (id, x) in [(1, 0.0), (2, 4.0)] {
            model
                .add_node(Node::new(NodeId::new(id), x, 0.0, 0.0))
                .unwrap();
        }
        model
            .add_member(Member::new(
                crate::model::MemberId::new(3),
                NodeId::new(1),
                NodeId::new(2),
                SectionId::new(2),
                0.0,
                crate::model::ElementKind::Frame,
            ))
            .unwrap();
        model
            .add_load_case(LoadCase::new(LoadCaseId::new(4), "LC"))
            .unwrap();
        model
            .add_load(crate::model::Load::Member {
                case: LoadCaseId::new(4),
                load,
            })
            .unwrap();
        model
            .add_combination(Combination::new(
                CombinationId::new(5),
                "ULS",
                vec![(LoadCaseId::new(4), 1.0)],
            ))
            .unwrap();
        // A pin at one end and a roller at the other. The rotations about the
        // member axis and about the vertical are held so the beam has no
        // mechanism, which leaves the bending rotation free at both ends.
        model
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(6),
                "PIN",
                Restraints::new(true, true, true, true, false, true),
            ))
            .unwrap();
        model
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(7),
                "ROLLER",
                Restraints::new(false, true, true, false, false, false),
            ))
            .unwrap();
        model
            .add_support(Support::new(NodeId::new(1), SupportDefinitionId::new(6)))
            .unwrap();
        model
            .add_support(Support::new(NodeId::new(2), SupportDefinitionId::new(7)))
            .unwrap();
        model.apply_supports().unwrap();
        model
    }

    #[test]
    fn a_uniform_member_load_reaches_the_supports() {
        let model = beam_model(MemberLoad::new(
            crate::model::MemberId::new(3),
            [0.0, 0.0, -5.0],
            [0.0; 3],
        ));
        let mut set = ElementSet::build(&model).expect("a valid beam");
        set.apply_supports(&model);
        let plan = plan(&model);
        let right_hand_side = plan
            .right_hand_side(&model, &set)
            .expect("a uniform load has a consistent equivalent");
        let displacement = crate::analysis::solve(
            &set,
            crate::analysis::assemble_stiffness(&set),
            &right_hand_side,
        )
        .expect("the beam solves");
        let reaction = crate::analysis::reactions(&set, &displacement, &right_hand_side);

        // 5 kN/m over 4 m is 20 kN, shared equally by the two supports.
        assert!((reaction[2] - 10.0).abs() < 1.0e-9, "{reaction:?}");
        assert!((reaction[8] - 10.0).abs() < 1.0e-9, "{reaction:?}");
    }

    #[test]
    fn a_member_moment_per_length_is_refused_rather_than_dropped() {
        let model = beam_model(MemberLoad::new(
            crate::model::MemberId::new(3),
            [0.0, 0.0, -1.0],
            [0.0, 1.0, 0.0],
        ));
        let set = ElementSet::build(&model).expect("a valid beam");
        let plan = plan(&model);
        assert_eq!(
            plan.right_hand_side(&model, &set).err(),
            Some(LoadError::MemberMoment {
                member: crate::model::MemberId::new(3),
            })
        );
    }

    /// Four corners held, with a pressure on either a shell or a patch.
    fn pressure_model(shell: bool) -> Model {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        for (id, x, y) in [(1, 0.0, 0.0), (2, 2.0, 0.0), (3, 2.0, 2.0), (4, 0.0, 2.0)] {
            model
                .add_node(Node::new(NodeId::new(id), x, y, 0.0))
                .unwrap();
        }
        let corners = [
            NodeId::new(1),
            NodeId::new(2),
            NodeId::new(3),
            NodeId::new(4),
        ];
        if shell {
            model
                .add_area(crate::model::Area::new(
                    crate::model::AreaId::new(5),
                    corners,
                    MaterialId::new(1),
                    0.02,
                    crate::model::AreaKind::Shell,
                ))
                .unwrap();
        } else {
            let knots = vec![0.0, 0.0, 1.0, 1.0];
            model
                .add_patch(crate::model::SplinePatch::unweighted(
                    crate::model::PatchId::new(5),
                    MaterialId::new(1),
                    0.02,
                    1,
                    1,
                    knots.clone(),
                    knots,
                    vec![
                        vec![NodeId::new(1), NodeId::new(2)],
                        vec![NodeId::new(4), NodeId::new(3)],
                    ],
                ))
                .unwrap();
        }
        model
            .add_load_case(LoadCase::new(LoadCaseId::new(6), "LC"))
            .unwrap();
        if shell {
            model
                .add_load(crate::model::Load::Area {
                    case: LoadCaseId::new(6),
                    load: crate::model::AreaLoad::new(crate::model::AreaId::new(5), -2.0),
                })
                .unwrap();
        } else {
            model
                .add_load(crate::model::Load::Patch {
                    case: LoadCaseId::new(6),
                    load: crate::model::PatchLoad::new(crate::model::PatchId::new(5), -2.0),
                })
                .unwrap();
        }
        model
            .add_combination(Combination::new(
                CombinationId::new(7),
                "ULS",
                vec![(LoadCaseId::new(6), 1.0)],
            ))
            .unwrap();
        model
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(8),
                "FIXED",
                Restraints::fixed(),
            ))
            .unwrap();
        for node in 1..=4 {
            model
                .add_support(Support::new(NodeId::new(node), SupportDefinitionId::new(8)))
                .unwrap();
        }
        model.apply_supports().unwrap();
        model
    }

    /// Sum of the transverse reactions of a model that cannot move.
    fn held_pressure(shell: bool) -> Real {
        let model = pressure_model(shell);
        let mut set = ElementSet::build(&model).expect("a valid surface");
        set.apply_supports(&model);
        let plan = LoadPlan::build(&model, CombinationId::new(7)).expect("a valid combination");
        let right_hand_side = plan
            .right_hand_side(&model, &set)
            .expect("a pressure has a consistent equivalent");
        // Nothing can move, so the reactions are exactly the negative of the
        // equivalent load.
        let reaction =
            crate::analysis::reactions(&set, &vec![0.0; set.dof_count()], &right_hand_side);
        (0..set.node_count())
            .map(|node| reaction[node * crate::element::DOF_PER_NODE + 2])
            .sum()
    }

    #[test]
    fn an_area_pressure_carries_its_total_force() {
        // 2 kN/m² over a 2 m by 2 m surface is 8 kN.
        let total = held_pressure(true);
        assert!((total - 8.0).abs() < 1.0e-9, "{total}");
    }

    #[test]
    fn a_patch_pressure_carries_its_total_force() {
        let total = held_pressure(false);
        assert!((total - 8.0).abs() < 1.0e-9, "{total}");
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
