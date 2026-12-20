//! Second-order analysis by P-Delta iteration.
//!
//! The linear solution says how each element is stressed; that stress changes
//! how stiff the element is against further movement. Iterating the two is the
//! P-Delta method: solve, recover each element's initial-stress state from its
//! own end forces, add the geometric stiffness, solve again, until the
//! displacement stops moving.
//!
//! Second order is a method, not a factor applied afterwards. The iteration
//! makes the assumption visible: if it does not settle, the analysis says so
//! instead of returning a number that looks like an answer.

use crate::analysis::{
    add_geometric, assemble_stiffness, solve, BuildError, ElementSet, LoadError, LoadPlan, Method,
    Provenance, SolveFailure,
};
use crate::element::InitialStress;
use crate::math::Real;
use crate::model::{CombinationId, Model, ObjectKind};

/// How hard the iteration works before it gives up.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PDelta {
    /// Iterations allowed after the linear solution.
    pub iterations: usize,
    /// Largest relative displacement change that counts as converged.
    pub tolerance: Real,
}

impl Default for PDelta {
    fn default() -> Self {
        Self {
            iterations: 20,
            tolerance: 1.0e-6,
        }
    }
}

/// Why a second-order analysis could not finish.
#[derive(Clone, Debug, PartialEq)]
pub enum PDeltaError {
    /// The model could not be turned into elements.
    Build(BuildError),
    /// The combination could not be turned into a load.
    Load(LoadError),
    /// A solve failed, which for a P-Delta run usually means the load has
    /// passed the buckling load and the tangent stiffness is no longer
    /// positive definite.
    Solve(SolveFailure),
    /// The displacement did not settle within the iteration limit.
    NotConverged {
        /// How many iterations were taken.
        iterations: usize,
        /// The last relative change.
        change: Real,
    },
}

impl std::fmt::Display for PDeltaError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Build(error) => write!(f, "{error}"),
            Self::Load(error) => write!(f, "{error}"),
            Self::Solve(error) => write!(f, "{error}"),
            Self::NotConverged { iterations, change } => write!(
                f,
                "the second-order iteration did not settle after {iterations} steps (last change {change:e})"
            ),
        }
    }
}

impl std::error::Error for PDeltaError {}

/// The converged second-order state.
#[derive(Clone, Debug)]
pub struct PDeltaResult {
    displacement: Vec<Real>,
    iterations: usize,
    provenance: Provenance,
}

impl PDeltaResult {
    /// Displacement over global degrees of freedom.
    pub fn displacement(&self) -> &[Real] {
        &self.displacement
    }

    /// How many iterations the solution took, counting from the linear one.
    pub fn iterations(&self) -> usize {
        self.iterations
    }

    /// What produced this state: solver, method and fingerprints.
    pub fn provenance(&self) -> Provenance {
        self.provenance
    }
}

/// Solves one combination with second-order effects.
pub fn p_delta(
    model: &Model,
    combination: CombinationId,
    settings: PDelta,
) -> Result<PDeltaResult, PDeltaError> {
    let mut set = ElementSet::build(model).map_err(PDeltaError::Build)?;
    set.apply_supports(model);
    let plan = LoadPlan::build(model, combination).map_err(PDeltaError::Load)?;
    let load = plan
        .right_hand_side(model, &set)
        .map_err(PDeltaError::Load)?;

    let mut displacement =
        solve(&set, assemble_stiffness(&set), &load).map_err(PDeltaError::Solve)?;
    for step in 0..settings.iterations {
        let stresses = initial_stresses(&set, &plan, &displacement);
        if std::env::var("PDELTA_DEBUG").is_ok() {
            eprintln!(
                "step {step} axial {:?}",
                stresses.iter().map(|s| s.axial).collect::<Vec<_>>()
            );
        }
        let mut tangent = assemble_stiffness(&set);
        add_geometric(&mut tangent, &set, &stresses);

        let next = solve(&set, tangent, &load).map_err(PDeltaError::Solve)?;

        let change = relative_change(&displacement, &next);
        displacement = next;
        if change <= settings.tolerance {
            let provenance = Provenance::for_method(Method::PDelta, model, &displacement);
            return Ok(PDeltaResult {
                displacement,
                iterations: step + 1,
                provenance,
            });
        }
    }
    let change = relative_change(&displacement, &displacement);
    Err(PDeltaError::NotConverged {
        iterations: settings.iterations,
        change,
    })
}

/// The largest relative change between two displacement fields.
///
/// Relative to the larger of the two, so a small model and a large one are held
/// to the same standard. A change from zero to zero counts as no change.
fn relative_change(before: &[Real], after: &[Real]) -> Real {
    let mut largest = 0.0_f64;
    for (old, new) in before.iter().zip(after) {
        let scale = old.abs().max(new.abs());
        if scale > 0.0 {
            largest = largest.max((new - old).abs() / scale);
        }
    }
    largest
}

/// The initial-stress state of every element, from its own end forces.
///
/// A member reads its axial force, a shell or patch its membrane resultants.
/// Both are tension positive, which is what the geometric stiffness expects:
/// tension stiffens and compression softens.
pub(crate) fn initial_stresses(
    set: &ElementSet,
    plan: &LoadPlan,
    displacement: &[Real],
) -> Vec<InitialStress> {
    set.elements()
        .iter()
        .map(|instance| {
            let element = instance.element();
            let source = instance.source();
            let local: Vec<Real> = element
                .dofs()
                .iter()
                .map(|&dof| displacement[dof])
                .collect();
            match source.kind {
                ObjectKind::Member => {
                    let distributed = plan
                        .element_load(source)
                        .map(|global| element.axes().mul_vec(global))
                        .unwrap_or(crate::math::Vec3::ZERO);
                    let forces = element
                        .end_forces(&local, distributed)
                        .unwrap_or_default();
                    // `end_forces` is the internal force vector `k·d − q`, so
                    // its first entry is minus the axial force at the start
                    // node. Negating it gives the tension-positive value the
                    // geometric stiffness expects: tension stiffens,
                    // compression softens.
                    InitialStress::axial(-forces.first().copied().unwrap_or(0.0))
                }
                ObjectKind::Area | ObjectKind::Patch => match element.resultants(&local) {
                    Some(forces) => InitialStress::membrane(forces.n11, forces.n22, forces.n12),
                    None => InitialStress::default(),
                },
                _ => InitialStress::default(),
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::element::DOF_PER_NODE;
    use crate::model::{
        Combination, ElementKind, Load, LoadCase, LoadCaseId, Material, MaterialId, Member,
        MemberId, NodalLoad, Node, NodeId, Restraints, Section, SectionId, Support,
        SupportDefinition, SupportDefinitionId,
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

    /// A cantilever along X with axial compression and a transverse tip load.
    fn beam_column(axial: Real, transverse: Real) -> Model {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section()).unwrap();
        let length = 6.0;
        let elements = 8;
        for step in 0..=elements {
            let x = length * step as Real / elements as Real;
            model
                .add_node(Node::new(NodeId::new(step as u32 + 1), x, 0.0, 0.0))
                .unwrap();
        }
        for step in 0..elements {
            model
                .add_member(Member::new(
                    MemberId::new(step as u32 + 10),
                    NodeId::new(step as u32 + 1),
                    NodeId::new(step as u32 + 2),
                    SectionId::new(2),
                    0.0,
                    ElementKind::Frame,
                ))
                .unwrap();
        }
        model
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(3),
                "FIXED",
                Restraints::fixed(),
            ))
            .unwrap();
        model
            .add_support(Support::new(NodeId::new(1), SupportDefinitionId::new(3)))
            .unwrap();
        // This section is far softer about z than about y, so left free the
        // column buckles out of plane at a fifth of the load the beam-column
        // formula describes. Holding the weak plane keeps the test on the
        // problem it is checking.
        model
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(6),
                "PLANE",
                Restraints::new(false, true, false, true, false, true),
            ))
            .unwrap();
        for step in 1..=elements {
            model
                .add_support(Support::new(
                    NodeId::new(step as u32 + 1),
                    SupportDefinitionId::new(6),
                ))
                .unwrap();
        }
        model.apply_supports().unwrap();

        model
            .add_load_case(LoadCase::new(LoadCaseId::new(4), "LC"))
            .unwrap();
        let tip = NodeId::new(elements as u32 + 1);
        model
            .add_load(Load::Nodal {
                case: LoadCaseId::new(4),
                load: NodalLoad::new(tip, [-axial, 0.0, -transverse], [0.0; 3]),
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
    }

    #[test]
    fn a_compressed_cantilever_matches_the_beam_column_formula() {
        let length: Real = 6.0;
        let modulus: Real = 210_000_000.0;
        let inertia: Real = 8.356e-5;
        let axial: Real = 600.0;
        let transverse: Real = 1.0;

        let model = beam_column(axial, transverse);
        let result = p_delta(&model, CombinationId::new(5), PDelta::default())
            .expect("the load is below the buckling load");
        assert!(result.iterations() >= 1);

        // The tip deflection of a cantilever under axial compression P and a
        // tip force F: F·L³/3EI amplified by 3(tan kL − kL)/(kL)³.
        let stiffness = modulus * inertia;
        let k = (axial / stiffness).sqrt();
        let k_l = k * length;
        let amplification = 3.0 * (k_l.tan() - k_l) / k_l.powi(3);
        let linear = transverse * length.powi(3) / (3.0 * stiffness);
        let expected = linear * amplification;

        let tip = 8 * DOF_PER_NODE;
        let found = result.displacement()[tip + 2].abs();
        assert!(
            (found - expected).abs() < 0.03 * expected,
            "{found} against {expected}"
        );
        // Second order makes it worse, never better.
        assert!(found > linear, "{found} against linear {linear}");
    }

    #[test]
    fn an_unloaded_column_needs_no_second_order_correction() {
        let model = beam_column(0.0, 1.0);
        let result =
            p_delta(&model, CombinationId::new(5), PDelta::default()).expect("a plain beam");
        // With no axial force the geometric stiffness is zero and the first
        // iteration changes nothing, so it converges immediately.
        assert_eq!(result.iterations(), 1);
    }
}
