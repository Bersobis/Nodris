//! The element set and the equation numbering.
//!
//! [`ElementSet::build`] turns a model into the elements the solver sees: one
//! frame or truss per member, one shell per area and one patch per spline
//! patch. Each element keeps a reference to the model object it came from, so
//! a result, a warning or a refusal can name the object instead of an index.
//!
//! Every model node owns six degrees of freedom, numbered by its position in
//! the model, and any node a mesher adds is numbered after them. The
//! [`EquationMap`] is the single table from a global degree of freedom to an
//! equation; it currently numbers every degree of freedom, and applying
//! supports and deactivating zero diagonals narrows it in a later step without
//! changing this one.

use crate::element::{
    node_dofs, Element, ElementError, FrameElement, IgaPatchElement, ShellElement, TrussElement,
    DOF_PER_NODE,
};
use crate::math::{BandedMatrix, Real, SolveError, Vec3};
use crate::model::{
    AreaId, AreaKind, ElementKind, Material, MaterialId, MemberId, Model, ModelIndex, NodeId,
    ObjectKind, ObjectRef, SectionId,
};
use crate::spline::{BSplinePatch, SplineError};

/// A diagonal at or below this fraction of the largest one counts as empty.
///
/// The threshold is relative because stiffness magnitudes span orders of
/// magnitude between a rotation and a translation, and between a thin shell and
/// a stiff frame. An absolute cutoff would deactivate a real degree of freedom
/// in one model and keep an empty one in another.
const ZERO_DIAGONAL_RELATIVE: Real = 1.0e-12;

/// Why a model could not be turned into an element set.
///
/// Every variant names the object that caused it. A model that reaches this
/// error is not analysable, and the caller reports the object rather than an
/// index into a list the user never sees.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum BuildError {
    /// An object references a node that is not in the model.
    MissingNode {
        /// The object that holds the reference.
        owner: ObjectRef,
        /// The missing node.
        node: NodeId,
    },
    /// A section, area or patch references a material that is not in the model.
    MissingMaterial {
        /// The object that holds the reference.
        owner: ObjectRef,
        /// The missing material.
        material: MaterialId,
    },
    /// A member references a section that is not in the model.
    MissingSection {
        /// The member.
        member: MemberId,
        /// The missing section.
        section: SectionId,
    },
    /// The formulation rejected the geometry or the properties.
    Element {
        /// The object the element was built from.
        owner: ObjectRef,
        /// The formulation's own error.
        source: ElementError,
    },
    /// The patch geometry could not be rebuilt from its knot vectors.
    Spline {
        /// The patch.
        owner: ObjectRef,
        /// The spline error.
        source: SplineError,
    },
    /// The area asks for a behaviour the kernel does not implement yet.
    UnsupportedAreaKind {
        /// The area.
        area: AreaId,
        /// The kind it asked for.
        kind: AreaKind,
    },
}

impl std::fmt::Display for BuildError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::MissingNode { owner, node } => write!(
                f,
                "{} {} references unknown node {}",
                owner.kind.as_str(),
                owner.id.unwrap_or(0),
                node.get()
            ),
            Self::MissingMaterial { owner, material } => write!(
                f,
                "{} {} references unknown material {}",
                owner.kind.as_str(),
                owner.id.unwrap_or(0),
                material.get()
            ),
            Self::MissingSection { member, section } => write!(
                f,
                "member {} references unknown section {}",
                member.get(),
                section.get()
            ),
            Self::Element { owner, source } => write!(
                f,
                "{} {} cannot be analysed: {source}",
                owner.kind.as_str(),
                owner.id.unwrap_or(0)
            ),
            Self::Spline { owner, source } => write!(
                f,
                "{} {} is not a usable patch: {source}",
                owner.kind.as_str(),
                owner.id.unwrap_or(0)
            ),
            Self::UnsupportedAreaKind { area, kind } => write!(
                f,
                "area {} is a {} area, and only a full shell is implemented",
                area.get(),
                kind.as_str()
            ),
        }
    }
}

impl std::error::Error for BuildError {}

/// One element in the analysis set, with the model object it came from.
pub struct ElementInstance {
    element: Box<dyn Element>,
    source: ObjectRef,
}

impl ElementInstance {
    /// The formulation, as the assembler sees it.
    pub fn element(&self) -> &dyn Element {
        self.element.as_ref()
    }

    /// The model object this element was built from.
    pub fn source(&self) -> ObjectRef {
        self.source
    }
}

/// Maps every global degree of freedom to an equation number, or to nothing.
///
/// A degree of freedom with no equation is restrained or carries no stiffness,
/// and its displacement is not a result. Reaction recovery reads the same table
/// backwards, so the map is the one place that knows which degrees of freedom
/// were solved.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EquationMap {
    equation_of_dof: Vec<Option<usize>>,
    dofs: Vec<usize>,
}

impl EquationMap {
    /// Numbers every degree of freedom, before supports and zero diagonals.
    pub fn all_free(dof_count: usize) -> Self {
        Self {
            equation_of_dof: (0..dof_count).map(Some).collect(),
            dofs: (0..dof_count).collect(),
        }
    }

    /// Numbers the degrees of freedom that are neither restrained nor empty.
    ///
    /// `restrained` is indexed by global degree of freedom, and `diagonal`
    /// holds the assembled stiffness diagonal. A free degree of freedom whose
    /// diagonal is at or below `empty` carries no stiffness at all: it is
    /// removed here rather than given a penalty, because a penalty would
    /// invent stiffness the model does not have.
    fn reduced(restrained: &[bool], diagonal: &[Real], empty: Real) -> (Self, usize) {
        let mut equation_of_dof = vec![None; restrained.len()];
        let mut dofs = Vec::new();
        let mut deactivated = 0;
        for dof in 0..restrained.len() {
            if restrained[dof] {
                continue;
            }
            // A NaN diagonal can only come from a non-finite stiffness, and it
            // must not be treated as a usable unknown.
            if diagonal[dof].is_nan() || diagonal[dof] <= empty {
                deactivated += 1;
                continue;
            }
            equation_of_dof[dof] = Some(dofs.len());
            dofs.push(dof);
        }
        (
            Self {
                equation_of_dof,
                dofs,
            },
            deactivated,
        )
    }

    /// Equation number of a global degree of freedom, if it has one.
    pub fn equation(&self, dof: usize) -> Option<usize> {
        self.equation_of_dof.get(dof).copied().flatten()
    }

    /// Global degree of freedom of an equation, the inverse of [`equation`].
    ///
    /// [`equation`]: EquationMap::equation
    pub fn dof(&self, equation: usize) -> Option<usize> {
        self.dofs.get(equation).copied()
    }

    /// Global degree of freedom of every equation, in equation order.
    pub fn dofs(&self) -> &[usize] {
        &self.dofs
    }

    /// True when the degree of freedom is part of the solved system.
    pub fn is_free(&self, dof: usize) -> bool {
        self.equation(dof).is_some()
    }

    /// Number of equations, which is the size of the solved system.
    pub fn equation_count(&self) -> usize {
        self.dofs.len()
    }

    /// Number of global degrees of freedom the map covers.
    pub fn dof_count(&self) -> usize {
        self.equation_of_dof.len()
    }
}

/// Every element of a model, with the numbering the solver will use.
pub struct ElementSet {
    instances: Vec<ElementInstance>,
    node_count: usize,
    equations: EquationMap,
    deactivated: usize,
}

impl ElementSet {
    /// Collects every member, area and patch in the model into one set.
    pub fn build(model: &Model) -> Result<Self, BuildError> {
        Self::with_mesh_nodes(model, 0)
    }

    /// Collects the elements and numbers `mesh_nodes` extra nodes after the
    /// model's own.
    ///
    /// A mesher that refines an area adds nodes the document does not hold;
    /// they take the next numbers, so an element that uses them is numbered
    /// like any other. Until a mesher exists the count is zero.
    pub fn with_mesh_nodes(model: &Model, mesh_nodes: usize) -> Result<Self, BuildError> {
        let index = model.index();
        let mut instances = Vec::new();

        for member in model.members() {
            let owner = ObjectRef::new(ObjectKind::Member, member.id.get());
            let start = index.node(member.start).ok_or(BuildError::MissingNode {
                owner,
                node: member.start,
            })?;
            let end = index.node(member.end).ok_or(BuildError::MissingNode {
                owner,
                node: member.end,
            })?;
            let section_position =
                index
                    .section(member.section)
                    .ok_or(BuildError::MissingSection {
                        member: member.id,
                        section: member.section,
                    })?;
            let section = &model.sections()[section_position];
            let material = material_of(
                model,
                &index,
                section.material,
                ObjectRef::new(ObjectKind::Section, section.id.get()),
            )?;
            let start_position = node_position(model, start);
            let end_position = node_position(model, end);
            let element: Box<dyn Element> = match member.kind {
                ElementKind::Frame => Box::new(
                    FrameElement::new(
                        start_position,
                        end_position,
                        member.rotation,
                        material,
                        section,
                        start,
                        end,
                    )
                    .map_err(|source| BuildError::Element { owner, source })?,
                ),
                ElementKind::Truss => Box::new(
                    TrussElement::new(
                        start_position,
                        end_position,
                        member.rotation,
                        material,
                        section,
                        start,
                        end,
                    )
                    .map_err(|source| BuildError::Element { owner, source })?,
                ),
            };
            instances.push(ElementInstance {
                element,
                source: owner,
            });
        }

        for area in model.areas() {
            let owner = ObjectRef::new(ObjectKind::Area, area.id.get());
            if area.kind != AreaKind::Shell {
                return Err(BuildError::UnsupportedAreaKind {
                    area: area.id,
                    kind: area.kind,
                });
            }
            let mut corners = [Vec3::ZERO; 4];
            let mut nodes = [0usize; 4];
            for (slot, &id) in area.nodes.iter().enumerate() {
                let node = index
                    .node(id)
                    .ok_or(BuildError::MissingNode { owner, node: id })?;
                nodes[slot] = node;
                corners[slot] = node_position(model, node);
            }
            let material = material_of(model, &index, area.material, owner)?;
            let shell = ShellElement::new(corners, area.thickness, material, nodes)
                .map_err(|source| BuildError::Element { owner, source })?;
            instances.push(ElementInstance {
                element: Box::new(shell),
                source: owner,
            });
        }

        for patch in model.patches() {
            let owner = ObjectRef::new(ObjectKind::Patch, patch.id.get());
            let mut net = Vec::with_capacity(patch.control_net.len());
            let mut nodes = Vec::with_capacity(patch.control_net.iter().map(Vec::len).sum());
            for row in &patch.control_net {
                let mut points = Vec::with_capacity(row.len());
                for &id in row {
                    let node = index
                        .node(id)
                        .ok_or(BuildError::MissingNode { owner, node: id })?;
                    nodes.push(node);
                    points.push(node_position(model, node));
                }
                net.push(points);
            }
            let weights: Vec<Real> = patch.weights.iter().flatten().copied().collect();
            let geometry = BSplinePatch::from_knots_weighted(
                &net,
                &weights,
                patch.knots_u.clone(),
                patch.knots_v.clone(),
            )
            .map_err(|source| BuildError::Spline { owner, source })?;
            let material = material_of(model, &index, patch.material, owner)?;
            let element = IgaPatchElement::new(geometry, patch.thickness, material, &nodes)
                .map_err(|source| BuildError::Element { owner, source })?;
            instances.push(ElementInstance {
                element: Box::new(element),
                source: owner,
            });
        }

        let node_count = model.nodes().len() + mesh_nodes;
        Ok(Self {
            instances,
            node_count,
            equations: EquationMap::all_free(node_count * DOF_PER_NODE),
            deactivated: 0,
        })
    }

    /// Narrows the numbering to the unknowns and returns how many degrees of
    /// freedom were deactivated for carrying no stiffness.
    ///
    /// A restrained degree of freedom is removed because the support holds it.
    /// A free degree of freedom whose assembled diagonal is zero is removed
    /// because nothing resists it: a truss has no rotational stiffness, a
    /// shell has no drilling stiffness, and a node no element touches has
    /// none of either. Removing them is what keeps the matrix positive
    /// definite without a fictitious penalty.
    pub fn apply_supports(&mut self, model: &Model) -> usize {
        let dof_count = self.dof_count();
        let mut diagonal = vec![0.0; dof_count];
        for instance in &self.instances {
            let element = instance.element();
            let dofs = element.dofs();
            let local = dofs.len();
            let stiffness = element.stiffness();
            for (row, &dof) in dofs.iter().enumerate() {
                diagonal[dof] += stiffness[row * local + row].abs();
            }
        }
        let largest = diagonal
            .iter()
            .fold(0.0_f64, |peak, value| peak.max(*value));
        let empty = (largest * ZERO_DIAGONAL_RELATIVE).max(f64::MIN_POSITIVE);

        let mut restrained = vec![false; dof_count];
        for (position, node) in model.nodes().iter().enumerate() {
            let Some(mask) = model.node_restraints(node.id) else {
                continue;
            };
            let flags = [mask.tx, mask.ty, mask.tz, mask.rx, mask.ry, mask.rz];
            for (component, &dof) in node_dofs(position).iter().enumerate() {
                restrained[dof] = flags[component];
            }
        }

        let (equations, deactivated) = EquationMap::reduced(&restrained, &diagonal, empty);
        self.equations = equations;
        self.deactivated = deactivated;
        deactivated
    }

    /// Degrees of freedom removed because they carried no stiffness.
    ///
    /// Restrained degrees of freedom are not counted here: they are held, not
    /// empty, and the two need different explanations in a report.
    pub fn deactivated(&self) -> usize {
        self.deactivated
    }

    /// The elements, in model order: members, then areas, then patches.
    pub fn elements(&self) -> &[ElementInstance] {
        &self.instances
    }

    /// Number of elements in the set.
    pub fn len(&self) -> usize {
        self.instances.len()
    }

    /// True when the model has no members, areas or patches.
    pub fn is_empty(&self) -> bool {
        self.instances.is_empty()
    }

    /// Nodes the numbering covers: the model's own plus any mesh nodes.
    pub fn node_count(&self) -> usize {
        self.node_count
    }

    /// Global degrees of freedom, six per node.
    pub fn dof_count(&self) -> usize {
        self.equations.dof_count()
    }

    /// The degree-of-freedom to equation table.
    pub fn equations(&self) -> &EquationMap {
        &self.equations
    }
}

/// Position of a node by its position in the model.
fn node_position(model: &Model, node: usize) -> Vec3 {
    let node = &model.nodes()[node];
    Vec3::new(node.x, node.y, node.z)
}

/// The assembled stiffness of an element set, in banded storage.
pub struct StiffnessMatrix {
    matrix: BandedMatrix,
    bandwidth: usize,
}

impl StiffnessMatrix {
    /// The banded matrix, ready for a factorisation.
    pub fn matrix(&self) -> &BandedMatrix {
        &self.matrix
    }

    /// Takes the matrix out for a factorisation that consumes it.
    pub fn into_matrix(self) -> BandedMatrix {
        self.matrix
    }

    /// Half-bandwidth the matrix was allocated with.
    pub fn bandwidth(&self) -> usize {
        self.bandwidth
    }
}

/// Half-bandwidth implied by the element connectivity, in equations.
///
/// An element couples its own degrees of freedom and nothing else, so the
/// widest entry it can write is the span of its equations. Taking the widest
/// span over all elements bounds the whole matrix, and the band never has to
/// grow while elements are added.
pub fn bandwidth_of(set: &ElementSet) -> usize {
    let mut bandwidth = 1;
    for instance in set.elements() {
        let mut first = usize::MAX;
        let mut last = 0;
        for &dof in instance.element().dofs() {
            if let Some(equation) = set.equations().equation(dof) {
                first = first.min(equation);
                last = last.max(equation);
            }
        }
        if first != usize::MAX {
            bandwidth = bandwidth.max(last - first + 1);
        }
    }
    bandwidth
}

/// Adds every element's stiffness into one banded matrix.
///
/// The matrix is allocated at the bandwidth [`bandwidth_of`] reports, so an
/// element never writes outside it and the allocation never grows. Degrees of
/// freedom without an equation are skipped: they carry no unknown, and their
/// stiffness would have nowhere to go.
pub fn assemble_stiffness(set: &ElementSet) -> StiffnessMatrix {
    let equations = set.equations();
    let size = equations.equation_count();
    let bandwidth = bandwidth_of(set);
    let mut matrix = BandedMatrix::new(size, bandwidth);

    for instance in set.elements() {
        let element = instance.element();
        let dofs = element.dofs();
        let local = dofs.len();
        debug_assert_eq!(
            element.stiffness().len(),
            local * local,
            "an element reports a square stiffness"
        );
        let mapped: Vec<Option<usize>> = dofs.iter().map(|&dof| equations.equation(dof)).collect();
        for (row, &row_equation) in mapped.iter().enumerate() {
            let Some(row_equation) = row_equation else {
                continue;
            };
            // The upper triangle only: `add_symmetric` writes both halves.
            for (column, &column_equation) in mapped.iter().enumerate().skip(row) {
                let Some(column_equation) = column_equation else {
                    continue;
                };
                let value = element.stiffness()[row * local + column];
                if value == 0.0 {
                    continue;
                }
                matrix.add_symmetric(row_equation, column_equation, value);
            }
        }
    }

    StiffnessMatrix { matrix, bandwidth }
}

/// Why the reduced system could not be solved.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SolveFailure {
    /// No degree of freedom is an unknown, so there is nothing to solve.
    NoFreeEquations,
    /// The reduced matrix is singular or not positive definite.
    Solve(SolveError),
}

impl std::fmt::Display for SolveFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NoFreeEquations => {
                write!(f, "no free degree of freedom: every one is held or empty")
            }
            Self::Solve(error) => write!(f, "{error}"),
        }
    }
}

impl std::error::Error for SolveFailure {}

/// Solves the reduced system and expands the answer to every global degree of
/// freedom.
///
/// `load` is indexed by global degree of freedom, like a result vector, and
/// only the entries that have an equation reach the solver. The displacement
/// of a restrained or deactivated degree of freedom is zero, which is what the
/// support means and what reaction recovery needs.
pub fn solve(
    set: &ElementSet,
    matrix: StiffnessMatrix,
    load: &[Real],
) -> Result<Vec<Real>, SolveFailure> {
    assert_eq!(
        load.len(),
        set.dof_count(),
        "the load vector is indexed by global degree of freedom"
    );
    let equations = set.equations();
    if equations.equation_count() == 0 {
        return Err(SolveFailure::NoFreeEquations);
    }

    let mut right_hand_side = vec![0.0; equations.equation_count()];
    for (dof, &value) in load.iter().enumerate() {
        if let Some(equation) = equations.equation(dof) {
            right_hand_side[equation] = value;
        }
    }

    let factored = matrix.into_matrix().factor().map_err(SolveFailure::Solve)?;
    factored
        .solve(&mut right_hand_side)
        .map_err(SolveFailure::Solve)?;

    let mut displacement = vec![0.0; set.dof_count()];
    for (equation, &dof) in equations.dofs().iter().enumerate() {
        displacement[dof] = right_hand_side[equation];
    }
    Ok(displacement)
}

/// `K·d` at every global degree of freedom, summed element by element.
///
/// The displacement vector is indexed by global degree of freedom, so a
/// restrained entry is zero and contributes nothing, exactly as the support
/// requires.
pub fn internal_forces(set: &ElementSet, displacement: &[Real]) -> Vec<Real> {
    assert_eq!(
        displacement.len(),
        set.dof_count(),
        "the displacement vector is indexed by global degree of freedom"
    );
    let mut forces = vec![0.0; set.dof_count()];
    for instance in set.elements() {
        let element = instance.element();
        let dofs = element.dofs();
        let local = dofs.len();
        let stiffness = element.stiffness();
        for (row, &dof) in dofs.iter().enumerate() {
            let mut force = 0.0;
            for (column, &other) in dofs.iter().enumerate() {
                force += stiffness[row * local + column] * displacement[other];
            }
            forces[dof] += force;
        }
    }
    forces
}

/// Reactions at the restrained degrees of freedom, `K·d − p`.
///
/// The result is indexed by global degree of freedom and is zero at every
/// degree of freedom that is not restrained: the residual there is roundoff,
/// and reporting it as a reaction would hide which support carried what.
pub fn reactions(set: &ElementSet, displacement: &[Real], load: &[Real]) -> Vec<Real> {
    let mut forces = internal_forces(set, displacement);
    for (dof, (force, applied)) in forces.iter_mut().zip(load).enumerate() {
        if set.equations().is_free(dof) {
            *force = 0.0;
        } else {
            *force -= applied;
        }
    }
    forces
}

/// Material of an object, or the object named in the error.
fn material_of<'a>(
    model: &'a Model,
    index: &ModelIndex,
    id: MaterialId,
    owner: ObjectRef,
) -> Result<&'a Material, BuildError> {
    let position = index.material(id).ok_or(BuildError::MissingMaterial {
        owner,
        material: id,
    })?;
    Ok(&model.materials()[position])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{
        Area, AreaId, Material, Member, MemberId, Node, PatchId, Restraints, Section, SectionId,
        SplinePatch, Support, SupportDefinition, SupportDefinitionId,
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

    /// Four nodes on the ground plane, a frame, a shell and a patch.
    fn mixed_model() -> Model {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section()).unwrap();
        for (id, x, y) in [(1, 0.0, 0.0), (2, 3.0, 0.0), (3, 3.0, 2.0), (4, 0.0, 2.0)] {
            model
                .add_node(Node::new(NodeId::new(id), x, y, 0.0))
                .unwrap();
        }
        model
            .add_member(Member::new(
                MemberId::new(5),
                NodeId::new(1),
                NodeId::new(2),
                SectionId::new(2),
                0.0,
                ElementKind::Frame,
            ))
            .unwrap();
        model
            .add_area(Area::new(
                AreaId::new(6),
                [
                    NodeId::new(1),
                    NodeId::new(2),
                    NodeId::new(3),
                    NodeId::new(4),
                ],
                MaterialId::new(1),
                0.02,
                AreaKind::Shell,
            ))
            .unwrap();
        model
            .add_patch(SplinePatch::unweighted(
                PatchId::new(7),
                MaterialId::new(1),
                0.02,
                1,
                1,
                vec![0.0, 0.0, 1.0, 1.0],
                vec![0.0, 0.0, 1.0, 1.0],
                vec![
                    vec![NodeId::new(1), NodeId::new(2)],
                    vec![NodeId::new(4), NodeId::new(3)],
                ],
            ))
            .unwrap();
        model
    }

    #[test]
    fn a_mixed_model_collects_one_element_per_object() {
        let set = ElementSet::build(&mixed_model()).expect("a valid mixed model");
        assert_eq!(set.len(), 3);
        assert_eq!(
            set.elements()
                .iter()
                .map(|instance| instance.source().kind)
                .collect::<Vec<_>>(),
            [ObjectKind::Member, ObjectKind::Area, ObjectKind::Patch]
        );
        assert_eq!(set.elements()[0].source().id, Some(5));
        assert_eq!(set.elements()[1].source().id, Some(6));
        assert_eq!(set.elements()[2].source().id, Some(7));
    }

    #[test]
    fn the_numbering_covers_every_model_node() {
        let set = ElementSet::build(&mixed_model()).expect("a valid mixed model");
        assert_eq!(set.node_count(), 4);
        assert_eq!(set.dof_count(), 24);
        assert_eq!(set.equations().equation_count(), 24);
        for dof in 0..24 {
            assert_eq!(set.equations().equation(dof), Some(dof));
            assert!(set.equations().is_free(dof));
        }
        assert_eq!(set.equations().equation(24), None);
    }

    #[test]
    fn mesh_nodes_take_the_next_numbers() {
        let set = ElementSet::with_mesh_nodes(&mixed_model(), 3).expect("a valid mixed model");
        assert_eq!(set.node_count(), 7);
        assert_eq!(set.dof_count(), 42);
        assert_eq!(set.equations().equation_count(), 42);
        // The elements still address the model's own nodes.
        assert_eq!(set.elements()[0].element().dofs()[0], 0);
    }

    #[test]
    fn every_element_addresses_its_own_nodes() {
        let set = ElementSet::build(&mixed_model()).expect("a valid mixed model");
        let frame = set.elements()[0].element();
        assert_eq!(frame.dofs(), [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]);

        let shell = set.elements()[1].element();
        assert_eq!(shell.dofs().len(), 4 * DOF_PER_NODE);
        assert_eq!(shell.dofs()[0], 0);
        assert_eq!(shell.dofs()[DOF_PER_NODE], DOF_PER_NODE);

        let patch = set.elements()[2].element();
        assert_eq!(patch.dofs().len(), 4 * DOF_PER_NODE);
        // Row-major net: (1, 2) then (4, 3).
        assert_eq!(patch.dofs()[0], 0);
        assert_eq!(patch.dofs()[DOF_PER_NODE], DOF_PER_NODE);
        assert_eq!(patch.dofs()[2 * DOF_PER_NODE], 3 * DOF_PER_NODE);
    }

    #[test]
    fn a_truss_member_becomes_a_truss_element() {
        let mut model = mixed_model();
        model
            .add_member(Member::new(
                MemberId::new(8),
                NodeId::new(2),
                NodeId::new(3),
                SectionId::new(2),
                0.0,
                ElementKind::Truss,
            ))
            .unwrap();
        let set = ElementSet::build(&model).expect("a valid mixed model");
        let truss = set.elements()[1].element();
        assert_eq!(truss.dofs().len(), 2 * DOF_PER_NODE);
        // A bar carries no rotational stiffness, so the assembler will
        // deactivate those degrees of freedom.
        assert_eq!(truss.stiffness()[3 * 12 + 3], 0.0);
    }

    #[test]
    fn a_patch_uses_the_knots_the_model_stores() {
        let mut model = mixed_model();
        for (id, x, y) in [(8, 1.0, 0.0), (9, 1.0, 2.0), (10, 2.0, 0.0), (11, 2.0, 2.0)] {
            model
                .add_node(Node::new(NodeId::new(id), x, y, 0.0))
                .unwrap();
        }
        model
            .add_patch(SplinePatch::unweighted(
                PatchId::new(12),
                MaterialId::new(1),
                0.02,
                2,
                1,
                vec![0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0],
                vec![0.0, 0.0, 1.0, 1.0],
                vec![
                    vec![NodeId::new(1), NodeId::new(4)],
                    vec![NodeId::new(8), NodeId::new(9)],
                    vec![NodeId::new(10), NodeId::new(11)],
                    vec![NodeId::new(2), NodeId::new(3)],
                ],
            ))
            .unwrap();
        let set = ElementSet::build(&model).expect("a patch with a non-uniform knot vector");
        let last = set.elements().last().expect("the patch is last");
        assert_eq!(last.element().dofs().len(), 8 * DOF_PER_NODE);
        assert!((last.element().length().powi(2) - 6.0).abs() < 1.0e-9);
    }

    #[test]
    fn a_missing_material_names_the_owner() {
        let mut model = Model::new();
        for (id, x) in [(1, 0.0), (2, 1.0)] {
            model
                .add_node(Node::new(NodeId::new(id), x, 0.0, 0.0))
                .unwrap();
        }
        model
            .add_section(Section::new(
                SectionId::new(3),
                "orphan",
                MaterialId::new(42),
                0.01,
                1.0e-5,
                1.0e-5,
                1.0e-5,
                0.0,
            ))
            .unwrap();
        model
            .add_member(Member::new(
                MemberId::new(4),
                NodeId::new(1),
                NodeId::new(2),
                SectionId::new(3),
                0.0,
                ElementKind::Frame,
            ))
            .unwrap();
        assert_eq!(
            ElementSet::build(&model).err(),
            Some(BuildError::MissingMaterial {
                owner: ObjectRef::new(ObjectKind::Section, 3),
                material: MaterialId::new(42),
            })
        );
    }

    #[test]
    fn a_membrane_area_is_refused_rather_than_analysed_as_a_shell() {
        let mut model = mixed_model();
        model
            .add_area(Area::new(
                AreaId::new(10),
                [
                    NodeId::new(1),
                    NodeId::new(2),
                    NodeId::new(3),
                    NodeId::new(4),
                ],
                MaterialId::new(1),
                0.02,
                AreaKind::Membrane,
            ))
            .unwrap();
        assert_eq!(
            ElementSet::build(&model).err(),
            Some(BuildError::UnsupportedAreaKind {
                area: AreaId::new(10),
                kind: AreaKind::Membrane,
            })
        );
    }

    #[test]
    fn a_clockwise_area_is_refused() {
        let mut model = mixed_model();
        model
            .add_area(Area::new(
                AreaId::new(11),
                [
                    NodeId::new(1),
                    NodeId::new(4),
                    NodeId::new(3),
                    NodeId::new(2),
                ],
                MaterialId::new(1),
                0.02,
                AreaKind::Shell,
            ))
            .unwrap();
        assert!(matches!(
            ElementSet::build(&model).err(),
            Some(BuildError::Element {
                source: ElementError::ClockwiseOrdering,
                ..
            })
        ));
    }

    #[test]
    fn an_empty_model_has_no_elements_and_no_equations() {
        let set = ElementSet::build(&Model::new()).expect("an empty model is valid");
        assert!(set.is_empty());
        assert_eq!(set.dof_count(), 0);
        assert_eq!(set.equations().equation_count(), 0);
    }

    /// The same stiffness as a dense matrix, built straight from the elements.
    fn dense_reference(set: &ElementSet) -> Vec<Real> {
        let size = set.equations().equation_count();
        let mut dense = vec![0.0; size * size];
        for instance in set.elements() {
            let element = instance.element();
            let dofs = element.dofs();
            let local = dofs.len();
            for (row, &row_dof) in dofs.iter().enumerate() {
                let Some(row_equation) = set.equations().equation(row_dof) else {
                    continue;
                };
                for (column, &column_dof) in dofs.iter().enumerate() {
                    let Some(column_equation) = set.equations().equation(column_dof) else {
                        continue;
                    };
                    dense[row_equation * size + column_equation] +=
                        element.stiffness()[row * local + column];
                }
            }
        }
        dense
    }

    #[test]
    fn the_assembled_matrix_matches_a_dense_reference() {
        let set = ElementSet::build(&mixed_model()).expect("a valid mixed model");
        let assembled = assemble_stiffness(&set);
        let dense = dense_reference(&set);
        let size = set.equations().equation_count();

        assert_eq!(assembled.matrix().dim(), size);
        for row in 0..size {
            for column in 0..size {
                let expected = dense[row * size + column];
                let actual = assembled.matrix().get(row, column);
                assert!(
                    (actual - expected).abs() <= 1.0e-9 * expected.abs().max(1.0),
                    "({row},{column}): {actual} against {expected}"
                );
            }
        }
    }

    #[test]
    fn the_assembled_matrix_is_symmetric() {
        let set = ElementSet::build(&mixed_model()).expect("a valid mixed model");
        let matrix = assemble_stiffness(&set);
        let size = matrix.matrix().dim();
        for row in 0..size {
            for column in 0..size {
                assert_eq!(
                    matrix.matrix().get(row, column),
                    matrix.matrix().get(column, row),
                    "({row},{column})"
                );
            }
        }
    }

    /// Three nodes in a line with two members, so each member couples twelve
    /// consecutive equations.
    fn chain_model() -> Model {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section()).unwrap();
        for (id, x) in [(1, 0.0), (2, 1.0), (3, 2.0)] {
            model
                .add_node(Node::new(NodeId::new(id), x, 0.0, 0.0))
                .unwrap();
        }
        for (id, start, end) in [(4, 1, 2), (5, 2, 3)] {
            model
                .add_member(Member::new(
                    MemberId::new(id),
                    NodeId::new(start),
                    NodeId::new(end),
                    SectionId::new(2),
                    0.0,
                    ElementKind::Frame,
                ))
                .unwrap();
        }
        model
    }

    #[test]
    fn the_bandwidth_follows_the_connectivity() {
        let set = ElementSet::build(&chain_model()).expect("a valid chain");
        assert_eq!(bandwidth_of(&set), 2 * DOF_PER_NODE);

        let assembled = assemble_stiffness(&set);
        assert_eq!(assembled.bandwidth(), 2 * DOF_PER_NODE);
        assert_eq!(assembled.matrix().bandwidth(), 2 * DOF_PER_NODE);
        assert_eq!(assembled.matrix().stored(), 18 * 2 * DOF_PER_NODE);
    }

    #[test]
    fn a_wider_element_widens_the_band() {
        let mut model = chain_model();
        // A member from the first node to the last couples equations 0 to 17,
        // three nodes apart instead of one.
        model
            .add_member(Member::new(
                MemberId::new(20),
                NodeId::new(1),
                NodeId::new(3),
                SectionId::new(2),
                0.0,
                ElementKind::Frame,
            ))
            .unwrap();
        let set = ElementSet::build(&model).expect("a valid chain");
        assert_eq!(bandwidth_of(&set), 3 * DOF_PER_NODE);
        assert_eq!(
            assemble_stiffness(&set).matrix().stored(),
            18 * 3 * DOF_PER_NODE
        );
    }

    #[test]
    fn an_empty_set_assembles_an_empty_matrix() {
        let set = ElementSet::build(&Model::new()).expect("an empty model is valid");
        let assembled = assemble_stiffness(&set);
        assert_eq!(assembled.matrix().dim(), 0);
        assert_eq!(assembled.matrix().stored(), 0);
        assert_eq!(assembled.bandwidth(), 1);
    }

    /// One bar along X: the first node is pinned, the second is held in Y and
    /// Z but free to move and rotate about the bar axis.
    fn bar_model() -> Model {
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
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(4),
                "PIN",
                Restraints::fixed(),
            ))
            .unwrap();
        model
            .add_support(Support::new(NodeId::new(1), SupportDefinitionId::new(4)))
            .unwrap();
        model
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(5),
                "ROLLER",
                Restraints::new(false, true, true, false, false, false),
            ))
            .unwrap();
        model
            .add_support(Support::new(NodeId::new(2), SupportDefinitionId::new(5)))
            .unwrap();
        model.apply_supports().unwrap();
        model
    }

    #[test]
    fn a_truss_solves_once_its_empty_rotations_are_deactivated() {
        let model = bar_model();
        let mut set = ElementSet::build(&model).expect("a valid bar");
        assert_eq!(set.apply_supports(&model), 3);

        // One unknown: the axial translation of the free end. The three free
        // rotations of that node carry no stiffness and are removed.
        assert_eq!(set.equations().equation_count(), 1);
        assert_eq!(set.equations().dofs(), [DOF_PER_NODE]);
        for dof in 0..DOF_PER_NODE {
            assert!(!set.equations().is_free(dof), "node 1 is held");
        }
        assert!(set.equations().is_free(DOF_PER_NODE));

        let mut load = vec![0.0; set.dof_count()];
        load[DOF_PER_NODE] = 100.0;
        let matrix = assemble_stiffness(&set);
        assert_eq!(matrix.matrix().dim(), 1);
        let displacement = solve(&set, matrix, &load).expect("one unknown solves");

        let axial = 210_000_000.0 * 5.38e-3 / 2.0;
        let expected = 100.0 / axial;
        assert!(
            (displacement[DOF_PER_NODE] - expected).abs() < 1.0e-12 * expected.abs(),
            "{displacement:?}"
        );
        assert_eq!(displacement[0], 0.0);

        let reaction = reactions(&set, &displacement, &load);
        assert!((reaction[0] + 100.0).abs() < 1.0e-9, "{reaction:?}");
        for dof in 1..set.dof_count() {
            assert!(reaction[dof].abs() < 1.0e-9, "{reaction:?}");
        }
    }

    /// One shell over four nodes, with nothing else in the model.
    fn shell_model() -> Model {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        for (id, x, y) in [(1, 0.0, 0.0), (2, 3.0, 0.0), (3, 3.0, 2.0), (4, 0.0, 2.0)] {
            model
                .add_node(Node::new(NodeId::new(id), x, y, 0.0))
                .unwrap();
        }
        model
            .add_area(Area::new(
                AreaId::new(6),
                [
                    NodeId::new(1),
                    NodeId::new(2),
                    NodeId::new(3),
                    NodeId::new(4),
                ],
                MaterialId::new(1),
                0.02,
                AreaKind::Shell,
            ))
            .unwrap();
        model
    }

    #[test]
    fn a_shell_deactivates_one_drilling_rotation_per_joint() {
        let model = shell_model();
        let mut set = ElementSet::build(&model).expect("a valid shell");
        assert_eq!(set.apply_supports(&model), 4);
        assert_eq!(set.equations().equation_count(), 4 * DOF_PER_NODE - 4);
        for node in 0..4 {
            assert!(!set.equations().is_free(node * DOF_PER_NODE + 5));
        }
    }

    #[test]
    fn a_node_no_element_touches_is_deactivated() {
        let mut model = bar_model();
        model
            .add_node(Node::new(NodeId::new(9), 5.0, 5.0, 5.0))
            .unwrap();
        let mut set = ElementSet::build(&model).expect("a valid bar");
        assert_eq!(set.apply_supports(&model), 3 + DOF_PER_NODE);
    }

    #[test]
    fn a_fully_restrained_model_has_nothing_to_solve() {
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

        let mut set = ElementSet::build(&model).expect("a valid bar");
        assert_eq!(set.apply_supports(&model), 0);
        assert_eq!(set.equations().equation_count(), 0);
        let matrix = assemble_stiffness(&set);
        assert_eq!(
            solve(&set, matrix, &vec![0.0; set.dof_count()]).err(),
            Some(SolveFailure::NoFreeEquations)
        );
    }
}
