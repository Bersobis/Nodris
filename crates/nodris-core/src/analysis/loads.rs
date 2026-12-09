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
    AreaId, CombinationId, Load, LoadCaseId, Material, MemberId, Model, NodeId, ObjectKind,
    ObjectRef, PatchId, Section,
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
                plan.add_self_weight(model, factor);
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
                self.add_member(
                    load.member,
                    scaled(load.force, factor),
                    scaled(load.moment, factor),
                );
            }
            Load::Area { load, .. } => self.add_area(load.area, load.pressure * factor),
            Load::Patch { load, .. } => self.add_patch(load.patch, load.pressure * factor),
        }
    }

    fn add_member(&mut self, member: MemberId, force: [Real; 3], moment: [Real; 3]) {
        match self.members.iter_mut().find(|entry| entry.member == member) {
            Some(entry) => {
                entry.force = sum(entry.force, force);
                entry.moment = sum(entry.moment, moment);
            }
            None => self.members.push(MemberEntry {
                member,
                force,
                moment,
            }),
        }
    }

    fn add_area(&mut self, area: AreaId, pressure: Real) {
        match self.areas.iter_mut().find(|entry| entry.0 == area) {
            Some(entry) => entry.1 += pressure,
            None => self.areas.push((area, pressure)),
        }
    }

    fn add_patch(&mut self, patch: PatchId, pressure: Real) {
        match self.patches.iter_mut().find(|entry| entry.0 == patch) {
            Some(entry) => entry.1 += pressure,
            None => self.patches.push((patch, pressure)),
        }
    }

    /// Adds the weight of every member, area and patch, scaled by the case.
    ///
    /// Weight is a downward global load derived from density, section area or
    /// thickness, and gravity. It is only ever added because a factored case
    /// asked for it: a solver that quietly included weight would make every
    /// result depend on a constant nobody wrote down.
    fn add_self_weight(&mut self, model: &Model, factor: Real) {
        let index = model.index();
        for member in model.members() {
            let Some(section) = index
                .section(member.section)
                .and_then(|position| model.sections().get(position))
            else {
                continue;
            };
            let Some(material) = index
                .material(section.material)
                .and_then(|position| model.materials().get(position))
            else {
                continue;
            };
            let line = member_weight(material, section) * factor;
            self.add_member(member.id, [0.0, 0.0, -line], [0.0; 3]);
        }
        for area in model.areas() {
            let Some(material) = index
                .material(area.material)
                .and_then(|position| model.materials().get(position))
            else {
                continue;
            };
            let pressure = surface_weight(material, area.thickness) * factor;
            self.add_area(area.id, -pressure);
        }
        for patch in model.patches() {
            let Some(material) = index
                .material(patch.material)
                .and_then(|position| model.materials().get(position))
            else {
                continue;
            };
            let pressure = surface_weight(material, patch.thickness) * factor;
            self.add_patch(patch.id, -pressure);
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
        let index = model.index();
        let mut right_hand_side = vec![0.0; set.dof_count()];
        for entry in &self.applied {
            let position = index
                .node(entry.node)
                .ok_or(LoadError::MissingNode { node: entry.node })?;
            let dofs = crate::element::node_dofs(position);
            let components: [Real; 6] = [
                entry.force[0],
                entry.force[1],
                entry.force[2],
                entry.moment[0],
                entry.moment[1],
                entry.moment[2],
            ];
            for (value, dof) in components.iter().zip(dofs) {
                add_force(&mut right_hand_side, set, dof, *value);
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
                add_force(&mut right_hand_side, set, dof, *value);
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

    /// The uniform global load this plan puts on one object, if any.
    ///
    /// Results read this to include the distributed load in an element's end
    /// forces, so the reported forces match the ones the solve used.
    pub fn element_load(&self, source: ObjectRef) -> Option<Vec3> {
        let id = source.id?;
        match source.kind {
            ObjectKind::Member => self
                .members
                .iter()
                .find(|entry| entry.member.get() == id)
                .map(|entry| Vec3::new(entry.force[0], entry.force[1], entry.force[2])),
            ObjectKind::Area => self
                .areas
                .iter()
                .find(|entry| entry.0.get() == id)
                .map(|entry| Vec3::new(0.0, 0.0, entry.1)),
            ObjectKind::Patch => self
                .patches
                .iter()
                .find(|entry| entry.0.get() == id)
                .map(|entry| Vec3::new(0.0, 0.0, entry.1)),
            _ => None,
        }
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

/// Adds a force to the equations the degree of freedom reaches.
///
/// A tied degree of freedom has no equation of its own, so the force follows
/// the constraint: `f_master += w · f_slave`. That is the transpose of the same
/// weights the stiffness uses, which is what keeps the load work-equivalent
/// rather than merely conserved.
fn add_force(right_hand_side: &mut [Real], set: &ElementSet, dof: usize, value: Real) {
    match set.ties().weights(dof) {
        Some(masters) => {
            for &(master, weight) in masters {
                right_hand_side[master] += value * weight;
            }
        }
        None => right_hand_side[dof] += value,
    }
}

/// Gravity, m/s².
const GRAVITY: Real = 9.81;

/// Downward line load of a member, kN/m.
pub fn member_weight(material: &Material, section: &Section) -> Real {
    material.density * section.area * GRAVITY / 1000.0
}

/// Downward surface load of an area or a patch, kN/m².
///
/// An area and a patch differ only in where they keep their thickness, so one
/// function serves both.
pub fn surface_weight(material: &Material, thickness: Real) -> Real {
    material.density * thickness * GRAVITY / 1000.0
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
        let reaction = crate::analysis::reactions(&set, &displacement, &right_hand_side)
            .expect("matching vectors");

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
            crate::analysis::reactions(&set, &vec![0.0; set.dof_count()], &right_hand_side)
                .expect("matching vectors");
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

    /// A column standing on a fixed base.
    fn column_model(self_weight: bool) -> Model {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section()).unwrap();
        for (id, z) in [(1, 0.0), (2, 3.0)] {
            model
                .add_node(Node::new(NodeId::new(id), 0.0, 0.0, z))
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
        let case = if self_weight {
            LoadCase::new(LoadCaseId::new(4), "SW").with_self_weight()
        } else {
            LoadCase::new(LoadCaseId::new(4), "SW")
        };
        model.add_load_case(case).unwrap();
        model
            .add_combination(Combination::new(
                CombinationId::new(5),
                "ULS",
                vec![(LoadCaseId::new(4), 1.0)],
            ))
            .unwrap();
        model
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(6),
                "FIXED",
                Restraints::fixed(),
            ))
            .unwrap();
        model
            .add_support(Support::new(NodeId::new(1), SupportDefinitionId::new(6)))
            .unwrap();
        model.apply_supports().unwrap();
        model
    }

    /// A patch with a truss hanging off the middle of one edge, so the member
    /// end is tied to two control points with equal weights.
    fn hanging_member_model() -> Model {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section()).unwrap();
        for (id, x, y) in [(1, 0.0, 0.0), (2, 0.0, 2.0), (3, 2.0, 0.0), (4, 2.0, 2.0)] {
            model
                .add_node(Node::new(NodeId::new(id), x, y, 0.0))
                .unwrap();
        }
        model
            .add_node(Node::new(NodeId::new(5), 0.0, 1.0, 0.0))
            .unwrap();
        model
            .add_node(Node::new(NodeId::new(6), -2.0, 1.0, 0.0))
            .unwrap();
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        model
            .add_patch(crate::model::SplinePatch::unweighted(
                crate::model::PatchId::new(7),
                MaterialId::new(1),
                0.02,
                1,
                1,
                knots.clone(),
                knots,
                vec![
                    vec![NodeId::new(1), NodeId::new(2)],
                    vec![NodeId::new(3), NodeId::new(4)],
                ],
            ))
            .unwrap();
        model
            .add_member(Member::new(
                crate::model::MemberId::new(8),
                NodeId::new(5),
                NodeId::new(6),
                SectionId::new(2),
                0.0,
                crate::model::ElementKind::Truss,
            ))
            .unwrap();
        model
            .add_load_case(LoadCase::new(LoadCaseId::new(9), "LC"))
            .unwrap();
        model
            .add_load(crate::model::Load::Nodal {
                case: LoadCaseId::new(9),
                load: crate::model::NodalLoad::new(NodeId::new(5), [0.0, 0.0, -10.0], [0.0; 3]),
            })
            .unwrap();
        model
            .add_combination(Combination::new(
                CombinationId::new(10),
                "ULS",
                vec![(LoadCaseId::new(9), 1.0)],
            ))
            .unwrap();
        model
    }

    #[test]
    fn a_load_on_a_tied_node_reaches_its_masters() {
        let model = hanging_member_model();
        let set = ElementSet::build(&model).expect("a valid hanging member");
        let plan = LoadPlan::build(&model, CombinationId::new(10)).expect("a valid combination");
        let right_hand_side = plan
            .right_hand_side(&model, &set)
            .expect("a tied load follows its tie");

        // Node 5 sits halfway along the edge, so each control point carries
        // half of the 10 kN pull and node 5 carries nothing itself.
        assert!(
            (right_hand_side[2] + 5.0).abs() < 1.0e-12,
            "{right_hand_side:?}"
        );
        assert!(
            (right_hand_side[8] + 5.0).abs() < 1.0e-12,
            "{right_hand_side:?}"
        );
        let tied = 4 * crate::element::DOF_PER_NODE + 2;
        assert!(right_hand_side[tied].abs() < 1.0e-12, "{right_hand_side:?}");

        // Nothing was lost on the way.
        let total: Real = right_hand_side.iter().sum();
        assert!((total + 10.0).abs() < 1.0e-12, "{right_hand_side:?}");
    }

    #[test]
    fn a_columns_base_reaction_equals_its_weight() {
        let model = column_model(true);
        let mut set = ElementSet::build(&model).expect("a valid column");
        set.apply_supports(&model);
        let plan = LoadPlan::build(&model, CombinationId::new(5)).expect("a valid combination");
        let right_hand_side = plan
            .right_hand_side(&model, &set)
            .expect("self-weight is a distributed load");
        let displacement = crate::analysis::solve(
            &set,
            crate::analysis::assemble_stiffness(&set),
            &right_hand_side,
        )
        .expect("the column solves");
        let reaction = crate::analysis::reactions(&set, &displacement, &right_hand_side)
            .expect("matching vectors");

        let weight = 7850.0 * 5.38e-3 * 9.81 / 1000.0 * 3.0;
        assert!((reaction[2] - weight).abs() < 1.0e-9, "{reaction:?}");
    }

    #[test]
    fn self_weight_is_only_there_when_the_case_asks_for_it() {
        let model = column_model(false);
        let plan = LoadPlan::build(&model, CombinationId::new(5)).expect("a valid combination");
        assert!(plan.is_empty());
    }
}
