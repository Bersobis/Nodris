//! Linear buckling factors.
//!
//! A buckling factor is the multiple of one reference load at which the elastic
//! stiffness plus that load's geometric stiffness becomes singular. It is an
//! elastic eigenvalue, not a code check: the report says so, because a factor of
//! 1.8 against an arbitrary reference is not the same statement as a utilisation
//! ratio against a design resistance.
//!
//! The eigenvalue problem is `K φ = λ (−Kg) φ`, with `Kg` built from the
//! reference combination. Power iteration on `K⁻¹(−Kg)` converges on the largest
//! `λ`, which is the smallest factor, and each mode already found is deflated in
//! the stiffness inner product so the sequence walks up the factors.

use crate::analysis::p_delta::initial_stresses;
use crate::analysis::{
    assemble_geometric, assemble_stiffness, solve, BuildError, ElementSet, LoadError, LoadPlan,
    Method, Provenance, SolveFailure,
};
use crate::math::{BandedMatrix, Real};
use crate::model::{CombinationId, Model};

/// How hard the iteration works before it gives up.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BucklingOptions {
    /// How many factors to extract.
    pub modes: usize,
    /// Iterations allowed per mode.
    pub iterations: usize,
    /// Largest relative change in the factor that counts as converged.
    pub tolerance: Real,
}

impl Default for BucklingOptions {
    fn default() -> Self {
        Self {
            modes: 1,
            iterations: 100,
            tolerance: 1.0e-8,
        }
    }
}

/// Why the factors could not be extracted.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum BucklingError {
    /// The model could not be turned into elements.
    Build(BuildError),
    /// The combination could not be turned into a load.
    Load(LoadError),
    /// The reference solve failed.
    Solve(SolveFailure),
    /// The reference load puts no element in compression, so there is no
    /// geometric stiffness to buckle against.
    NoCompression,
    /// A factor did not settle within the iteration limit.
    NotConverged {
        /// The mode index, counting from zero.
        mode: usize,
    },
}

impl std::fmt::Display for BucklingError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Build(error) => write!(f, "{error}"),
            Self::Load(error) => write!(f, "{error}"),
            Self::Solve(error) => write!(f, "{error}"),
            Self::NoCompression => write!(
                f,
                "the reference load puts no element in compression, so nothing can buckle"
            ),
            Self::NotConverged { mode } => write!(f, "buckling mode {mode} did not converge"),
        }
    }
}

impl std::error::Error for BucklingError {}

/// One buckling mode.
#[derive(Clone, Debug, PartialEq)]
pub struct BucklingMode {
    factor: Real,
    shape: Vec<Real>,
}

impl BucklingMode {
    /// The multiple of the reference load at which this mode buckles.
    pub fn factor(&self) -> Real {
        self.factor
    }

    /// The mode shape over global degrees of freedom.
    pub fn shape(&self) -> &[Real] {
        &self.shape
    }
}

/// The factors of one reference combination.
#[derive(Clone, Debug)]
pub struct BucklingReport {
    combination: CombinationId,
    modes: Vec<BucklingMode>,
    provenance: Provenance,
}

impl BucklingReport {
    /// The reference combination the factors are measured against.
    pub fn combination(&self) -> CombinationId {
        self.combination
    }

    /// The factors, in ascending order.
    pub fn modes(&self) -> &[BucklingMode] {
        &self.modes
    }

    /// What produced these numbers.
    ///
    /// Named so a result cannot be mistaken for a code check: the factor is an
    /// elastic eigenvalue of the model, and its meaning depends entirely on the
    /// reference load it was measured against.
    pub fn method(&self) -> &'static str {
        self.provenance.method().as_str()
    }

    /// The full tag: solver, method, mode count and fingerprints.
    pub fn provenance(&self) -> Provenance {
        self.provenance
    }
}

/// Extracts the lowest buckling factors for one reference combination.
pub fn analyze_buckling(
    model: &Model,
    combination: CombinationId,
    options: BucklingOptions,
) -> Result<BucklingReport, BucklingError> {
    let mut set = ElementSet::build(model).map_err(BucklingError::Build)?;
    set.apply_supports(model);
    let plan = LoadPlan::build(model, combination).map_err(BucklingError::Load)?;
    let load = plan
        .right_hand_side(model, &set)
        .map_err(BucklingError::Load)?;

    let stiffness = assemble_stiffness(&set);
    let reference = solve(&set, assemble_stiffness(&set), &load).map_err(BucklingError::Solve)?;
    let stresses = initial_stresses(&set, &plan, &reference);
    if stresses.iter().all(|stress| stress.axial >= 0.0) {
        return Err(BucklingError::NoCompression);
    }

    // Under compression the geometric stiffness is negative definite, so the
    // eigenvalues of `K⁻¹Kg` are negative and their reciprocals, taken with the
    // sign flipped back, are the buckling factors.
    let geometric = assemble_geometric(&set, &stresses);
    let geometric = geometric.matrix();
    let elastic = stiffness.matrix().clone();
    let factored = stiffness
        .into_matrix()
        .factor()
        .map_err(|error| BucklingError::Solve(SolveFailure::Solve(error)))?;

    let size = elastic.dim();
    let mut modes: Vec<Vec<Real>> = Vec::with_capacity(options.modes);
    let mut found = Vec::with_capacity(options.modes);
    for index in 0..options.modes {
        let mut shape = vec![1.0; size];
        deflate(&mut shape, &modes, &elastic);
        if normalise(&mut shape, &elastic).is_none() {
            return Err(BucklingError::NotConverged { mode: index });
        }

        let mut factor = 0.0;
        let mut converged = false;
        for _ in 0..options.iterations {
            let mut next = geometric.mul_vec(&shape);
            factored
                .solve(&mut next)
                .map_err(|error| BucklingError::Solve(SolveFailure::Solve(error)))?;
            deflate(&mut next, &modes, &elastic);
            if normalise(&mut next, &elastic).is_none() {
                return Err(BucklingError::NotConverged { mode: index });
            }

            let quotient = geometric_quotient(geometric, &next);
            let next_factor = if quotient < 0.0 {
                -1.0 / quotient
            } else {
                return Err(BucklingError::NotConverged { mode: index });
            };
            let change = (next_factor - factor).abs();
            shape = next;
            factor = next_factor;
            if change <= options.tolerance * factor.abs() {
                converged = true;
                break;
            }
        }
        if !converged {
            return Err(BucklingError::NotConverged { mode: index });
        }

        found.push(BucklingMode {
            factor,
            shape: expand(&shape, &set),
        });
        modes.push(shape);
    }

    let factors: Vec<Real> = found.iter().map(|mode| mode.factor).collect();
    let provenance =
        Provenance::for_method(Method::Buckling, model, &factors).with_modes(found.len());
    Ok(BucklingReport {
        combination,
        modes: found,
        provenance,
    })
}

/// `φᵀKgφ` for a stiffness-normalised `φ`, which is minus the reciprocal of the
/// factor.
fn geometric_quotient(geometric: &BandedMatrix, x: &[Real]) -> Real {
    let product = geometric.mul_vec(x);
    x.iter().zip(&product).map(|(a, b)| a * b).sum()
}

/// Removes the component of `x` along each mode already found, in the stiffness
/// inner product.
fn deflate(x: &mut [Real], modes: &[Vec<Real>], elastic: &BandedMatrix) {
    for mode in modes {
        let product = elastic.mul_vec(mode);
        let denominator: Real = mode.iter().zip(&product).map(|(a, b)| a * b).sum();
        if denominator <= 0.0 {
            continue;
        }
        let numerator: Real = x.iter().zip(&product).map(|(a, b)| a * b).sum();
        let projection = numerator / denominator;
        for (value, basis) in x.iter_mut().zip(mode) {
            *value -= projection * basis;
        }
    }
}

/// Scales `x` so that `xᵀKx = 1`.
fn normalise(x: &mut [Real], elastic: &BandedMatrix) -> Option<Real> {
    let product = elastic.mul_vec(x);
    let norm: Real = x.iter().zip(&product).map(|(a, b)| a * b).sum();
    if norm.is_nan() || !norm.is_finite() || norm <= 0.0 {
        return None;
    }
    let scale = norm.sqrt();
    for value in x.iter_mut() {
        *value /= scale;
    }
    Some(scale)
}

/// Expands an equation-space shape to the global degree-of-freedom space.
fn expand(shape: &[Real], set: &ElementSet) -> Vec<Real> {
    let mut expanded = vec![0.0; set.dof_count()];
    for (equation, &dof) in set.equations().dofs().iter().enumerate() {
        expanded[dof] = shape[equation];
    }
    expanded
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

    /// A cantilever along X under a 100 kN reference compression, held in the
    /// weak plane so the factors are the strong-axis ones.
    fn reference_column() -> Model {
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
        model
            .add_load(Load::Nodal {
                case: LoadCaseId::new(4),
                load: NodalLoad::new(
                    NodeId::new(elements as u32 + 1),
                    [-100.0, 0.0, 0.0],
                    [0.0; 3],
                ),
            })
            .unwrap();
        model
            .add_combination(Combination::new(
                CombinationId::new(5),
                "REF",
                vec![(LoadCaseId::new(4), 1.0)],
            ))
            .unwrap();
        model
    }

    /// Euler cantilever factors: `β²·EI/(L²·P_ref)` with `βL = (2n−1)π/2`.
    ///
    /// These are the buckling roots of a fixed-free column, not the vibration
    /// ones: a cantilever vibrates at `βL = 1.8751` but buckles at `π/2`.
    fn euler_factor(beta: Real, reference: Real) -> Real {
        let modulus: Real = 210_000_000.0;
        let inertia: Real = 8.356e-5;
        let length: Real = 6.0;
        beta * beta * modulus * inertia / (length * length * reference)
    }

    #[test]
    fn a_cantilevers_first_factor_matches_euler() {
        let model = reference_column();
        let report = analyze_buckling(
            &model,
            CombinationId::new(5),
            BucklingOptions {
                modes: 1,
                ..BucklingOptions::default()
            },
        )
        .expect("the column has a buckling factor");

        assert_eq!(report.method(), "linear buckling");
        assert_eq!(report.combination(), CombinationId::new(5));
        let expected = euler_factor(std::f64::consts::FRAC_PI_2, 100.0);
        let found = report.modes()[0].factor();
        assert!(
            (found - expected).abs() < 0.01 * expected,
            "{found} against {expected}"
        );
        assert_eq!(report.modes()[0].shape().len(), 9 * DOF_PER_NODE);
    }

    #[test]
    fn the_second_mode_is_deflated_and_lands_near_euler() {
        let model = reference_column();
        let report = analyze_buckling(
            &model,
            CombinationId::new(5),
            BucklingOptions {
                modes: 2,
                ..BucklingOptions::default()
            },
        )
        .expect("two factors");

        let first = report.modes()[0].factor();
        let second = report.modes()[1].factor();
        assert!(second > first, "{first} then {second}");

        // The second buckling root of a fixed-free column is 3π/2.
        let expected = euler_factor(1.5 * std::f64::consts::PI, 100.0);
        assert!(
            (second - expected).abs() < 0.05 * expected,
            "{second} against {expected}"
        );
    }

    #[test]
    fn a_reference_load_in_tension_has_no_buckling_factor() {
        let mut model = reference_column();
        // Flip the reference to tension by adding an opposing case.
        model
            .add_load_case(LoadCase::new(LoadCaseId::new(7), "TENSION"))
            .unwrap();
        model
            .add_load(Load::Nodal {
                case: LoadCaseId::new(7),
                load: NodalLoad::new(NodeId::new(9), [200.0, 0.0, 0.0], [0.0; 3]),
            })
            .unwrap();
        model
            .add_combination(Combination::new(
                CombinationId::new(8),
                "PULL",
                vec![(LoadCaseId::new(7), 1.0)],
            ))
            .unwrap();

        assert_eq!(
            analyze_buckling(&model, CombinationId::new(8), BucklingOptions::default()).err(),
            Some(BucklingError::NoCompression)
        );
    }
}
