//! Natural modes of the elastic system.
//!
//! Modal analysis runs on the elastic stiffness and the lumped mass, never on a
//! tangent stiffness. A frequency computed from a second-order state answers a
//! different question, and mixing the two would hide which stiffness produced
//! the number.
//!
//! The modes are found by inverse iteration: repeated solves of `K x = M y`
//! converge on the smallest eigenvalue, and each mode already found is
//! projected out of the next iterate so the sequence moves up the spectrum.
//! Every mode is normalised against the mass matrix, so `shape` is comparable
//! between modes and between models.

use crate::analysis::{assemble_stiffness, BuildError, ElementSet, SolveFailure};
use crate::math::{Real, SolveError, SparseMatrix};
use crate::model::Model;

/// How many inverse iterations a mode may take before it is called unconverged.
const MAX_ITERATIONS: usize = 200;

/// Relative change in the eigenvalue that counts as converged.
const CONVERGENCE: Real = 1.0e-10;

/// Why the modes could not be extracted.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ModalError {
    /// The model could not be turned into elements.
    Build(BuildError),
    /// No degree of freedom is an unknown, so nothing can move.
    NoFreeEquations,
    /// A degree of freedom with an equation carries no mass.
    NoMass {
        /// The equation whose mass is zero.
        equation: usize,
    },
    /// The reduced stiffness could not be factorised.
    Solve(SolveError),
    /// A mode did not settle within the iteration limit.
    NotConverged {
        /// The mode index, counting from zero.
        mode: usize,
    },
}

impl std::fmt::Display for ModalError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Build(error) => write!(f, "{error}"),
            Self::NoFreeEquations => write!(f, "no free degree of freedom to vibrate"),
            Self::NoMass { equation } => {
                write!(f, "equation {equation} carries no mass")
            }
            Self::Solve(error) => write!(f, "{error}"),
            Self::NotConverged { mode } => {
                write!(f, "mode {mode} did not converge")
            }
        }
    }
}

impl std::error::Error for ModalError {}

impl From<SolveFailure> for ModalError {
    fn from(failure: SolveFailure) -> Self {
        match failure {
            SolveFailure::NoFreeEquations => Self::NoFreeEquations,
            // Modal analysis builds its own vectors from the set, so a length
            // mismatch cannot come from here; it is still mapped rather than
            // panicked on.
            SolveFailure::Length { .. } => Self::NoFreeEquations,
            SolveFailure::Solve(error) => Self::Solve(error),
            SolveFailure::Part { source, .. } => Self::Solve(source),
        }
    }
}

/// One natural mode.
#[derive(Clone, Debug, PartialEq)]
pub struct Mode {
    eigenvalue: Real,
    shape: Vec<Real>,
}

impl Mode {
    /// The eigenvalue, which is the square of the angular frequency.
    pub fn eigenvalue(&self) -> Real {
        self.eigenvalue
    }

    /// Angular frequency in rad/s.
    pub fn angular_frequency(&self) -> Real {
        self.eigenvalue.max(0.0).sqrt()
    }

    /// Frequency in Hz.
    pub fn frequency(&self) -> Real {
        self.angular_frequency() / (2.0 * std::f64::consts::PI)
    }

    /// The mode shape over global degrees of freedom, mass-normalised.
    ///
    /// A restrained degree of freedom is zero: it does not move.
    pub fn shape(&self) -> &[Real] {
        &self.shape
    }
}

/// The first `count` natural modes of the model, in ascending frequency.
pub fn natural_modes(model: &Model, count: usize) -> Result<Vec<Mode>, ModalError> {
    let mut set = ElementSet::build(model).map_err(ModalError::Build)?;
    set.apply_supports(model);
    let equations = set.equations();
    let size = equations.equation_count();
    if size == 0 {
        return Err(ModalError::NoFreeEquations);
    }

    // Lumped mass, gathered per degree of freedom and then restricted to the
    // equations. A degree of freedom with no equation has no unknown, so its
    // mass belongs to nothing.
    let mut mass = vec![0.0; set.dof_count()];
    for instance in set.elements() {
        let element = instance.element();
        for (&dof, &value) in element.dofs().iter().zip(element.lumped_mass()) {
            mass[dof] += value;
        }
    }
    let mut equation_mass = Vec::with_capacity(size);
    for (equation, &dof) in equations.dofs().iter().enumerate() {
        let value = mass[dof];
        if value.is_nan() || value <= 0.0 {
            return Err(ModalError::NoMass { equation });
        }
        equation_mass.push(value);
    }

    let stiffness = assemble_stiffness(&set).into_matrix();
    // The factorisation consumes its copy, and the Rayleigh quotient needs the
    // matrix itself, so one clone is kept for the multiplication.
    let factored = stiffness.clone().factor().map_err(ModalError::Solve)?;

    let mut modes: Vec<Vec<Real>> = Vec::with_capacity(count);
    let mut found = Vec::with_capacity(count);
    for index in 0..count {
        let mut shape = vec![1.0; size];
        orthogonalise(&mut shape, &modes, &equation_mass);
        normalise(&mut shape, &equation_mass).ok_or(ModalError::NoMass { equation: 0 })?;

        let mut eigenvalue = 0.0;
        let mut converged = false;
        for _ in 0..MAX_ITERATIONS {
            let mut next: Vec<Real> = shape
                .iter()
                .zip(&equation_mass)
                .map(|(value, weight)| value * weight)
                .collect();
            factored.solve(&mut next).map_err(ModalError::Solve)?;
            orthogonalise(&mut next, &modes, &equation_mass);
            if normalise(&mut next, &equation_mass).is_none() {
                return Err(ModalError::NotConverged { mode: index });
            }

            let quotient = rayleigh(&stiffness, &next, &equation_mass);
            let change = (quotient - eigenvalue).abs();
            shape = next;
            eigenvalue = quotient;
            if change <= CONVERGENCE * eigenvalue.abs().max(Real::MIN_POSITIVE) {
                converged = true;
                break;
            }
        }
        if !converged {
            return Err(ModalError::NotConverged { mode: index });
        }

        found.push(Mode {
            eigenvalue,
            shape: expand(&shape, &set),
        });
        modes.push(shape);
    }
    Ok(found)
}

/// `xᵀKx / xᵀMx` for a mass-normalised `x`.
fn rayleigh(stiffness: &SparseMatrix, x: &[Real], mass: &[Real]) -> Real {
    let stiffness_x = stiffness.mul_vec(x);
    let numerator: Real = x.iter().zip(&stiffness_x).map(|(a, b)| a * b).sum();
    let denominator: Real = x.iter().zip(mass).map(|(a, m)| a * a * m).sum();
    if denominator > 0.0 {
        numerator / denominator
    } else {
        Real::INFINITY
    }
}

/// Removes the component of `x` along each mode already found, in the mass
/// inner product.
fn orthogonalise(x: &mut [Real], modes: &[Vec<Real>], mass: &[Real]) {
    for mode in modes {
        let projection: Real = x
            .iter()
            .zip(mode)
            .zip(mass)
            .map(|((a, b), m)| a * b * m)
            .sum();
        for ((value, basis), m) in x.iter_mut().zip(mode).zip(mass) {
            *value -= projection * basis / m.max(Real::MIN_POSITIVE) * m;
        }
    }
}

/// Scales `x` so that `xᵀMx = 1`.
fn normalise(x: &mut [Real], mass: &[Real]) -> Option<Real> {
    let norm: Real = x.iter().zip(mass).map(|(a, m)| a * a * m).sum();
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
    use crate::model::{
        ElementKind, Material, MaterialId, Member, MemberId, Node, NodeId, Restraints, Section,
        SectionId, Support, SupportDefinition, SupportDefinitionId,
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

    /// A cantilever of `elements` members along X, fixed at the first node.
    ///
    /// Every other node is held against everything except the transverse
    /// translation and its rotation, so the only mode in the model is the
    /// bending one the closed form describes. Left free, a torsion mode of this
    /// section comes in below the first bending mode.
    fn cantilever(elements: usize) -> Model {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section()).unwrap();
        let length = 2.0;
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
                SupportDefinitionId::new(4),
                "BENDING",
                Restraints::new(true, true, false, true, false, true),
            ))
            .unwrap();
        for step in 1..=elements {
            model
                .add_support(Support::new(
                    NodeId::new(step as u32 + 1),
                    SupportDefinitionId::new(4),
                ))
                .unwrap();
        }
        model.apply_supports().unwrap();
        model
    }

    /// First Euler–Bernoulli cantilever frequency, Hz.
    fn cantilever_frequency() -> Real {
        let length: Real = 2.0;
        let modulus: Real = 210_000_000_000.0;
        let inertia: Real = 8.356e-5;
        let mass_per_length: Real = 7850.0 * 5.38e-3;
        let beta: Real = 1.875_104_032_379_487;
        beta * beta / (2.0 * std::f64::consts::PI)
            * (modulus * inertia / (mass_per_length * length.powi(4))).sqrt()
    }

    #[test]
    fn a_cantilevers_first_frequency_matches_the_closed_form() {
        let modes = natural_modes(&cantilever(8), 1).expect("the cantilever has modes");
        assert_eq!(modes.len(), 1);
        let closed = cantilever_frequency();
        let found = modes[0].frequency();
        // Eight elements with a lumped mass sit within a couple of percent of
        // the closed form: the discretisation, not the extraction, is what
        // stands between them.
        assert!(
            (found - closed).abs() < 0.02 * closed,
            "{found} against {closed}"
        );
        assert!(modes[0].eigenvalue() > 0.0);
    }

    #[test]
    fn modes_come_out_in_ascending_order_and_orthogonal() {
        let modes = natural_modes(&cantilever(8), 2).expect("the cantilever has modes");
        assert_eq!(modes.len(), 2);
        assert!(modes[1].eigenvalue() > modes[0].eigenvalue());

        // Mass-normalised shapes are orthogonal in the mass inner product.
        let mass = lumped_mass(&cantilever(8));
        let first = modes[0].shape();
        let second = modes[1].shape();
        let inner: Real = first
            .iter()
            .zip(second)
            .zip(&mass)
            .map(|((a, b), m)| a * b * m)
            .sum();
        assert!(inner.abs() < 1.0e-8, "{inner}");
    }

    /// Lumped mass per global degree of freedom, for the orthogonality check.
    fn lumped_mass(model: &Model) -> Vec<Real> {
        let mut set = ElementSet::build(model).unwrap();
        set.apply_supports(model);
        let mut mass = vec![0.0; set.dof_count()];
        for instance in set.elements() {
            let element = instance.element();
            for (&dof, &value) in element.dofs().iter().zip(element.lumped_mass()) {
                mass[dof] += value;
            }
        }
        mass
    }

    #[test]
    fn a_model_with_no_free_degree_of_freedom_has_no_modes() {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section()).unwrap();
        model
            .add_node(Node::new(NodeId::new(1), 0.0, 0.0, 0.0))
            .unwrap();
        model
            .add_node(Node::new(NodeId::new(2), 1.0, 0.0, 0.0))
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
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(4),
                "FIXED",
                Restraints::fixed(),
            ))
            .unwrap();
        for node in [1, 2] {
            model
                .add_support(Support::new(NodeId::new(node), SupportDefinitionId::new(4)))
                .unwrap();
        }
        model.apply_supports().unwrap();
        assert_eq!(
            natural_modes(&model, 1).err(),
            Some(ModalError::NoFreeEquations)
        );
    }
}
