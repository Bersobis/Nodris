//! Results of one combination, in the shape a report or a panel reads.
//!
//! The result structs hold plain numbers keyed by the model's own ids, never by
//! the solver's equation numbers: an id survives a renumbering, a reorder or a
//! refinement, and it is what a table row, a CSV column and a selected object
//! all name. Serialisation belongs to the IO layer, which knows the document
//! format; nothing here depends on it.
//!
//! Displacements and reactions are per node in global components. Member end
//! forces are in the member's local axes, start node first, the same order
//! [`Element::end_forces`] returns. Shell and patch resultants are at the
//! element centre, in its local axes.
//!
//! [`Element::end_forces`]: crate::element::Element::end_forces

use crate::analysis::{
    assemble_stiffness, classify, reactions, solve_timed, BuildError, Diagnostic, ElementSet,
    LoadError, LoadPlan, Method, Provenance, SolveFailure, SolvePart, SolveStats,
};
use crate::element::{ShellForces, DOF_PER_NODE};
use crate::math::{Real, Vec3};
use crate::model::{CombinationId, MemberId, Model, NodeId, ObjectKind, ObjectRef};

/// Why a combination could not be turned into results.
#[derive(Clone, Debug, PartialEq)]
pub enum ReportError {
    /// The model could not be turned into elements.
    Build(BuildError),
    /// The combination could not be turned into a load.
    Load(LoadError),
    /// The reduced system could not be solved.
    Solve(SolveFailure),
    /// An element could not produce its end forces.
    Element(crate::element::ElementError),
}

impl std::fmt::Display for ReportError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Build(error) => write!(f, "{error}"),
            Self::Load(error) => write!(f, "{error}"),
            Self::Solve(error) => write!(f, "{error}"),
            Self::Element(error) => write!(f, "{error}"),
        }
    }
}

impl std::error::Error for ReportError {}

/// Displacement and reaction of one node, in global components.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NodeResult {
    /// The node.
    pub node: NodeId,
    /// Translations then rotations, in model units.
    pub displacement: [Real; DOF_PER_NODE],
    /// Force then moment the supports carry, zero where the node is free.
    pub reaction: [Real; DOF_PER_NODE],
}

/// End forces of one member, in its local axes.
#[derive(Clone, Debug, PartialEq)]
pub struct MemberResult {
    /// The member.
    pub member: MemberId,
    /// Axial, shear and moment at the start node, then at the end node.
    pub end_forces: Vec<Real>,
}

/// Resultants of one area or patch at its centre, in local axes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ShellResult {
    /// The area or patch.
    pub owner: ObjectRef,
    /// Membrane forces, bending moments and transverse shears.
    pub forces: ShellForces,
}

/// Every result of one combination.
#[derive(Clone, Debug)]
pub struct AnalysisReport {
    combination: CombinationId,
    nodes: Vec<NodeResult>,
    members: Vec<MemberResult>,
    shells: Vec<ShellResult>,
    stats: SolveStats,
    parts: Vec<SolvePart>,
    diagnostics: Vec<Diagnostic>,
    provenance: Provenance,
}

impl AnalysisReport {
    /// Solves one combination and collects its results.
    pub fn assemble(model: &Model, combination: CombinationId) -> Result<Self, ReportError> {
        let mut set = ElementSet::build(model).map_err(ReportError::Build)?;
        set.apply_supports(model);
        let plan = LoadPlan::build(model, combination).map_err(ReportError::Load)?;
        let load = plan
            .right_hand_side(model, &set)
            .map_err(ReportError::Load)?;
        let started = std::time::Instant::now();
        let (displacement, choice) =
            solve_timed(&set, assemble_stiffness(&set), &load).map_err(ReportError::Solve)?;
        let elapsed = started.elapsed();
        let reaction = reactions(&set, &displacement, &load).map_err(ReportError::Solve)?;

        let mut nodes = Vec::with_capacity(model.nodes().len());
        for (position, node) in model.nodes().iter().enumerate() {
            let dofs = crate::element::node_dofs(position);
            let mut node_displacement = [0.0; DOF_PER_NODE];
            let mut node_reaction = [0.0; DOF_PER_NODE];
            for (component, &dof) in dofs.iter().enumerate() {
                node_displacement[component] = displacement[dof];
                node_reaction[component] = reaction[dof];
            }
            nodes.push(NodeResult {
                node: node.id,
                displacement: node_displacement,
                reaction: node_reaction,
            });
        }

        let mut members = Vec::new();
        let mut shells = Vec::new();
        for instance in set.elements() {
            let element = instance.element();
            let source = instance.source();
            let local: Vec<Real> = element
                .dofs()
                .iter()
                .map(|&dof| displacement[dof])
                .collect();
            let distributed = plan
                .element_load(source)
                .map(|global| element.axes().mul_vec(global))
                .unwrap_or(Vec3::ZERO);
            match source.kind {
                ObjectKind::Member => {
                    if let Some(id) = source.id {
                        members.push(MemberResult {
                            member: MemberId::new(id),
                            end_forces: element
                                .end_forces(&local, distributed)
                                .map_err(ReportError::Element)?,
                        });
                    }
                }
                ObjectKind::Area | ObjectKind::Patch => {
                    if let Some(forces) = element.resultants(&local) {
                        shells.push(ShellResult {
                            owner: source,
                            forces,
                        });
                    }
                }
                _ => {}
            }
        }

        let stats = SolveStats::of(&set)
            .with_choice(&choice)
            .with_elapsed(elapsed);
        let diagnostics = classify(model, &stats);
        let provenance = Provenance::for_method(Method::Linear, model, &displacement);
        Ok(Self {
            combination,
            nodes,
            members,
            shells,
            stats,
            parts: choice.parts().to_vec(),
            diagnostics,
            provenance,
        })
    }

    /// What produced these results: solver, method and fingerprints.
    pub fn provenance(&self) -> Provenance {
        self.provenance
    }

    /// What the solve had to do: equations, removals, bandwidth and timing.
    pub fn stats(&self) -> SolveStats {
        self.stats
    }

    /// The connected parts the system was solved in, with the joints of each.
    pub fn parts(&self) -> &[SolvePart] {
        &self.parts
    }

    /// Model diagnostics and solver warnings, in one list with their class.
    pub fn diagnostics(&self) -> &[Diagnostic] {
        &self.diagnostics
    }

    /// The combination these results belong to.
    pub fn combination(&self) -> CombinationId {
        self.combination
    }

    /// One result per model node, in model order.
    pub fn nodes(&self) -> &[NodeResult] {
        &self.nodes
    }

    /// One result per member element, in model element order.
    pub fn members(&self) -> &[MemberResult] {
        &self.members
    }

    /// One result per area or patch element, in model element order.
    pub fn shells(&self) -> &[ShellResult] {
        &self.shells
    }

    /// The result of one node, if it is in the model.
    pub fn node(&self, node: NodeId) -> Option<&NodeResult> {
        self.nodes.iter().find(|result| result.node == node)
    }

    /// The result of one member, if it carried a load or took part.
    pub fn member(&self, member: MemberId) -> Option<&MemberResult> {
        self.members.iter().find(|result| result.member == member)
    }

    /// The result of one area or patch, if it took part.
    pub fn shell(&self, owner: ObjectRef) -> Option<&ShellResult> {
        self.shells.iter().find(|result| result.owner == owner)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::{DiagnosticClass, Method};
    use crate::model::{
        Combination, ElementKind, Load, LoadCase, LoadCaseId, Material, MaterialId, Member,
        NodalLoad, Node, Section, SectionId, Support, SupportDefinition, SupportDefinitionId,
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

    /// A 2 m cantilever along X with a 1 kN tip load downwards.
    fn cantilever_model() -> Model {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section()).unwrap();
        for (id, x) in [(1, 0.0), (2, 2.0)] {
            model
                .add_node(Node::new(NodeId::new(id), x, 0.0, 0.0))
                .unwrap();
        }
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
            .add_load_case(LoadCase::new(LoadCaseId::new(4), "LC"))
            .unwrap();
        model
            .add_load(Load::Nodal {
                case: LoadCaseId::new(4),
                load: NodalLoad::new(NodeId::new(2), [0.0, 0.0, -1.0], [0.0; 3]),
            })
            .unwrap();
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

    use crate::model::Restraints;

    #[test]
    fn a_cantilever_matches_the_closed_form() {
        let model = cantilever_model();
        let report =
            AnalysisReport::assemble(&model, CombinationId::new(5)).expect("a valid model");

        let length: Real = 2.0;
        let stiffness: Real = 210_000_000.0 * 8.356e-5;
        let tip = 1.0 * length.powi(3) / (3.0 * stiffness);

        let root = report.node(NodeId::new(1)).expect("the root node");
        let free = report.node(NodeId::new(2)).expect("the tip node");
        assert!(
            (free.displacement[2] + tip).abs() < 1.0e-9 * tip,
            "{free:?}"
        );
        // The tip rotation follows from the same closed form.
        let rotation = 1.0 * length.powi(2) / (2.0 * stiffness);
        assert!(
            (free.displacement[4] - rotation).abs() < 1.0e-9 * rotation,
            "{free:?}"
        );

        // The root carries the load back.
        assert!((root.reaction[2] - 1.0).abs() < 1.0e-9, "{root:?}");
        assert!(
            (root.reaction[4] + 1.0 * length).abs() < 1.0e-9,
            "{root:?}"
        );
        assert!(free.reaction.iter().all(|value| value.abs() < 1.0e-12));

        // The member reports the same shear and moment at its fixed end.
        let member = report.member(MemberId::new(3)).expect("the member");
        assert_eq!(member.end_forces.len(), 2 * DOF_PER_NODE);
        assert!(
            (member.end_forces[2] - 1.0).abs() < 1.0e-9,
            "{:?}",
            member.end_forces
        );
        assert!(
            (member.end_forces[4] + 1.0 * length).abs() < 1.0e-9,
            "{:?}",
            member.end_forces
        );
        assert!(report.shells().is_empty());
    }

    #[test]
    fn three_methods_carry_distinct_tags() {
        let model = cantilever_model();
        let linear =
            AnalysisReport::assemble(&model, CombinationId::new(5)).expect("a valid model");
        let second_order = crate::analysis::p_delta(
            &model,
            CombinationId::new(5),
            crate::analysis::PDelta::default(),
        )
        .expect("the cantilever has no axial load to buckle under");

        assert_eq!(linear.provenance().method(), Method::Linear);
        assert_eq!(second_order.provenance().method(), Method::PDelta);
        assert_ne!(
            linear.provenance().method(),
            second_order.provenance().method()
        );
        // Same model, so the same model fingerprint. This cantilever carries no
        // axial load, so the second-order iteration changes nothing: the two
        // answers are equal and so are their fingerprints, which is the
        // property a fingerprint should have.
        assert_eq!(
            linear.provenance().model_fingerprint(),
            second_order.provenance().model_fingerprint()
        );
        assert_eq!(
            linear.provenance().result_fingerprint(),
            second_order.provenance().result_fingerprint()
        );
        assert!(linear.provenance().render().starts_with("nodris linear"));
        assert!(second_order
            .provenance()
            .render()
            .starts_with("nodris p-delta"));

        // A third method: buckling of the same cantilever under an added
        // axial compression, so a third tag is compared and not assumed.
        let mut compressed = cantilever_model();
        compressed
            .add_load(Load::Nodal {
                case: LoadCaseId::new(4),
                load: NodalLoad::new(NodeId::new(2), [-1.0, 0.0, 0.0], [0.0; 3]),
            })
            .unwrap();
        let buckling = crate::analysis::analyze_buckling(
            &compressed,
            CombinationId::new(5),
            crate::analysis::BucklingOptions::default(),
        )
        .expect("the compressed cantilever has a buckling factor");
        assert_eq!(buckling.provenance().method(), Method::Buckling);
        assert_ne!(linear.provenance().method(), buckling.provenance().method());
        assert_ne!(
            second_order.provenance().method(),
            buckling.provenance().method()
        );
    }

    #[test]
    fn two_separate_frames_report_two_parts() {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section()).unwrap();
        for (id, x) in [(1, 0.0), (2, 2.0), (3, 10.0), (4, 12.0)] {
            model
                .add_node(Node::new(NodeId::new(id), x, 0.0, 0.0))
                .unwrap();
        }
        model
            .add_member(Member::new(
                MemberId::new(10),
                NodeId::new(1),
                NodeId::new(2),
                SectionId::new(2),
                0.0,
                ElementKind::Frame,
            ))
            .unwrap();
        model
            .add_member(Member::new(
                MemberId::new(11),
                NodeId::new(3),
                NodeId::new(4),
                SectionId::new(2),
                0.0,
                ElementKind::Frame,
            ))
            .unwrap();
        model
            .add_load_case(LoadCase::new(LoadCaseId::new(12), "LC"))
            .unwrap();
        for (node, force) in [(2, -1.0), (4, -2.0)] {
            model
                .add_load(Load::Nodal {
                    case: LoadCaseId::new(12),
                    load: NodalLoad::new(NodeId::new(node), [0.0, 0.0, force], [0.0; 3]),
                })
                .unwrap();
        }
        model
            .add_combination(Combination::new(
                CombinationId::new(13),
                "ULS",
                vec![(LoadCaseId::new(12), 1.0)],
            ))
            .unwrap();
        model
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(14),
                "FIXED",
                Restraints::fixed(),
            ))
            .unwrap();
        for node in [1, 3] {
            model
                .add_support(Support::new(
                    NodeId::new(node),
                    SupportDefinitionId::new(14),
                ))
                .unwrap();
        }
        model.apply_supports().unwrap();

        let report =
            AnalysisReport::assemble(&model, CombinationId::new(13)).expect("two frames solve");
        assert_eq!(report.parts().len(), 2);
        assert_eq!(report.stats().parts(), 2);
        assert_eq!(report.parts()[0].nodes(), &[NodeId::new(2)]);
        assert_eq!(report.parts()[1].nodes(), &[NodeId::new(4)]);
        let stiffness = 210_000_000.0 * 8.356e-5;
        let tip2 = report.node(NodeId::new(2)).expect("tip of first frame");
        let tip4 = report.node(NodeId::new(4)).expect("tip of second frame");
        assert!((tip2.displacement[2] + 1.0 * 8.0 / (3.0 * stiffness)).abs() < 1.0e-12);
        assert!((tip4.displacement[2] + 2.0 * 8.0 / (3.0 * stiffness)).abs() < 1.0e-12);
        assert!(report
            .diagnostics()
            .iter()
            .any(|d| d.message().contains("2 connected parts")));
    }

    #[test]
    fn a_truss_reports_its_deactivated_rotations() {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section()).unwrap();
        for (id, x) in [(1, 0.0), (2, 2.0)] {
            model
                .add_node(Node::new(NodeId::new(id), x, 0.0, 0.0))
                .unwrap();
        }
        model
            .add_member(Member::new(
                MemberId::new(3),
                NodeId::new(1),
                NodeId::new(2),
                SectionId::new(2),
                0.0,
                ElementKind::Truss,
            ))
            .unwrap();
        model
            .add_load_case(LoadCase::new(LoadCaseId::new(4), "LC"))
            .unwrap();
        model
            .add_load(Load::Nodal {
                case: LoadCaseId::new(4),
                load: NodalLoad::new(NodeId::new(2), [1.0, 0.0, 0.0], [0.0; 3]),
            })
            .unwrap();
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

        let report =
            AnalysisReport::assemble(&model, CombinationId::new(5)).expect("a valid truss");
        // The bar carries axial force only, so the five other degrees of
        // freedom at its free node carry no stiffness.
        assert_eq!(report.stats().deactivated(), 5);
        assert_eq!(report.stats().equations(), 1);
        assert!(report.stats().bandwidth() >= 1);
        assert!(report.stats().stored() >= 1);

        // Both classes are present: the truss is a model fact, the removals a
        // fact about the run.
        assert!(report
            .diagnostics()
            .iter()
            .any(|diagnostic| diagnostic.class() == DiagnosticClass::Model));
        assert!(report.diagnostics().iter().any(|diagnostic| {
            diagnostic.class() == DiagnosticClass::Solver
                && diagnostic.message().contains("carried no stiffness")
        }));
    }

    #[test]
    fn a_loaded_shell_reports_its_resultants() {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        for (id, x, y) in [(1, 0.0, 0.0), (2, 2.0, 0.0), (3, 2.0, 2.0), (4, 0.0, 2.0)] {
            model
                .add_node(Node::new(NodeId::new(id), x, y, 0.0))
                .unwrap();
        }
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
                    vec![NodeId::new(1), NodeId::new(4)],
                    vec![NodeId::new(2), NodeId::new(3)],
                ],
            ))
            .unwrap();
        model
            .add_load_case(LoadCase::new(LoadCaseId::new(6), "LC"))
            .unwrap();
        model
            .add_load(Load::Patch {
                case: LoadCaseId::new(6),
                load: crate::model::PatchLoad::new(crate::model::PatchId::new(5), -1.0),
            })
            .unwrap();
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
        for node in [2, 3] {
            model
                .add_support(Support::new(NodeId::new(node), SupportDefinitionId::new(8)))
                .unwrap();
        }
        model.apply_supports().unwrap();

        let report =
            AnalysisReport::assemble(&model, CombinationId::new(7)).expect("a valid model");
        assert_eq!(report.shells().len(), 1);
        let forces = report.shells()[0].forces;
        assert_eq!(report.shells()[0].owner.kind, ObjectKind::Patch);

        for value in [
            forces.n11, forces.n22, forces.n12, forces.m11, forces.m22, forces.m12, forces.v13,
            forces.v23,
        ] {
            assert!(value.is_finite(), "{forces:?}");
        }
        // A transverse pressure bends the patch: the bending moment carries it
        // and the membrane forces stay far smaller. On this coarse single
        // degree-1 patch the 2 m cantilever gives a hogging moment near
        // -1 kN·m/m at its centre (the continuum strip value is -0.5), so the
        // sign and scale both matter.
        assert!(
            (forces.m11 + 1.0).abs() < 0.25,
            "centre moment {forces:?}"
        );
        assert!(forces.m11.abs() > forces.n11.abs(), "{forces:?}");
        assert!(forces.m11.abs() > 5.0 * forces.m22.abs(), "{forces:?}");
        assert!(report.shell(ObjectRef::new(ObjectKind::Patch, 5)).is_some());
        assert!(report.members().is_empty());
    }
}
