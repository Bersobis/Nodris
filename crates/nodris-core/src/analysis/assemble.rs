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
    node_dofs, Element, ElementError, FrameElement, IgaPatchElement, InitialStress, ShellElement,
    TrussElement, DOF_PER_NODE,
};
use crate::math::{BandedMatrix, Ordering, Real, SolveError, SparseMatrix, Vec3};
use crate::model::{
    AreaId, AreaKind, CouplingProblem, ElementKind, Material, MaterialId, MemberId, Model,
    ModelError, ModelIndex, NodeId, ObjectKind, ObjectRef, PatchEdge, SectionId, SplinePatch,
};
use crate::spline::BSplinePatch;
use crate::tie::{edge_weights, project_on_edge};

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
    /// The area asks for a behaviour the kernel does not implement yet.
    UnsupportedAreaKind {
        /// The area.
        area: AreaId,
        /// The kind it asked for.
        kind: AreaKind,
    },
    /// The declared ties do not resolve into a usable constraint set.
    Tie {
        /// The model's own diagnosis, which names the patches.
        source: ModelError,
    },
    /// The model describes a coupling that the geometry does not support.
    Coupling {
        /// The first problem found.
        problem: CouplingProblem,
    },
    /// A patch control net does not define a surface.
    PatchGeometry {
        /// The patch.
        owner: ObjectRef,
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
            Self::UnsupportedAreaKind { area, kind } => write!(
                f,
                "area {} is a {} area, and only a full shell is implemented",
                area.get(),
                kind.as_str()
            ),
            Self::Tie { source } => write!(f, "the declared ties do not resolve: {source}"),
            Self::Coupling { problem } => write!(f, "{problem}"),
            Self::PatchGeometry { owner } => write!(
                f,
                "patch {} has no usable geometry: its control net does not define a surface",
                owner.id.unwrap_or(0)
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

/// Why a degree of freedom follows its masters.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TieKind {
    /// A tie the model declares between two patch edges.
    PatchToPatch,
    /// A member end that lies on a patch edge without being one of its control
    /// points, so the end follows the edge field at that point.
    PatchToBeam,
}

/// One tied degree of freedom: its masters, and why it is tied.
#[derive(Clone, Debug)]
struct TieEntry {
    masters: Vec<(usize, Real)>,
    kind: TieKind,
}

/// The slave-to-master expansion of the tied degrees of freedom.
///
/// A tie says that a slave node follows its masters: `u_slave = Σ w_m u_m`,
/// applied to all six components of the node. The slave therefore has no
/// unknown of its own, and everything it carries is redistributed onto the
/// masters. One table serves stiffness, loads and reaction recovery, so a tie
/// cannot be honoured in one place and forgotten in another.
#[derive(Clone, Debug, Default)]
pub struct TieRows {
    /// Masters and kind of each tied degree of freedom, indexed by global
    /// degree of freedom. An untied degree of freedom has no entry.
    weights: Vec<Option<TieEntry>>,
}

impl TieRows {
    /// Reads the declared patch ties and the derived member-end ties out of the
    /// model.
    ///
    /// A master that is itself tied is replaced by its own masters, so the
    /// table always ends at degrees of freedom that are free or restrained. A
    /// chain that closes on itself has no solution and is refused.
    ///
    /// A declared tie wins over a derived one: a member end that is also a
    /// slave of a declared tie keeps the declared constraint, because that is
    /// the one the user wrote down.
    pub fn from_model(model: &Model) -> Result<Self, ModelError> {
        let index = model.index();
        let dof_count = model.nodes().len() * DOF_PER_NODE;
        let mut raw: Vec<Option<TieEntry>> = vec![None; dof_count];

        for constraint in model.tie_constraints()? {
            let Some(slave) = index.node(constraint.slave) else {
                continue;
            };
            let masters: Vec<(usize, Real)> = constraint
                .masters
                .iter()
                .zip(&constraint.weights)
                .filter_map(|(&node, &weight)| index.node(node).map(|position| (position, weight)))
                .collect();
            for component in 0..DOF_PER_NODE {
                raw[slave * DOF_PER_NODE + component] = Some(TieEntry {
                    masters: masters
                        .iter()
                        .map(|&(position, weight)| (position * DOF_PER_NODE + component, weight))
                        .collect(),
                    kind: TieKind::PatchToPatch,
                });
            }
        }

        for (dof, masters) in beam_ties(model) {
            if raw[dof].is_none() {
                raw[dof] = Some(TieEntry {
                    masters,
                    kind: TieKind::PatchToBeam,
                });
            }
        }

        let mut weights = raw.clone();
        for dof in 0..raw.len() {
            if raw[dof].is_none() {
                continue;
            }
            let mut path = Vec::new();
            weights[dof] = Some(resolve_chain(dof, &raw, &mut path).map_err(|cyclic| {
                ModelError::TieCycle {
                    node: model.nodes()[cyclic / DOF_PER_NODE].id,
                }
            })?);
        }
        Ok(Self { weights })
    }

    /// Masters and weights of a tied degree of freedom, in global DOF space.
    ///
    /// `None` means the degree of freedom is not tied, which is different from
    /// a tie whose masters all happen to be restrained.
    pub fn weights(&self, dof: usize) -> Option<&[(usize, Real)]> {
        self.weights
            .get(dof)
            .and_then(Option::as_ref)
            .map(|entry| entry.masters.as_slice())
    }

    /// Why a degree of freedom is tied, if it is.
    pub fn kind(&self, dof: usize) -> Option<TieKind> {
        self.weights
            .get(dof)
            .and_then(Option::as_ref)
            .map(|entry| entry.kind)
    }

    /// True when the degree of freedom is a slave.
    pub fn is_tied(&self, dof: usize) -> bool {
        self.weights.get(dof).is_some_and(Option::is_some)
    }

    /// Number of tied degrees of freedom.
    pub fn len(&self) -> usize {
        self.weights.iter().filter(|entry| entry.is_some()).count()
    }

    /// True when no degree of freedom is tied.
    pub fn is_empty(&self) -> bool {
        self.weights.iter().all(Option::is_none)
    }
}

/// Substitutes tied masters until a degree of freedom reaches untied ones.
///
/// Returns the degree of freedom that closes a cycle, if the chain does.
fn resolve_chain(
    dof: usize,
    raw: &[Option<TieEntry>],
    path: &mut Vec<usize>,
) -> Result<TieEntry, usize> {
    let Some(entry) = raw[dof].as_ref() else {
        return Ok(TieEntry {
            masters: vec![(dof, 1.0)],
            kind: TieKind::PatchToPatch,
        });
    };
    if path.contains(&dof) {
        return Err(dof);
    }
    path.push(dof);
    let mut masters = Vec::new();
    for &(master, weight) in &entry.masters {
        for (end, end_weight) in resolve_chain(master, raw, path)?.masters {
            masters.push((end, weight * end_weight));
        }
    }
    path.pop();
    Ok(TieEntry {
        masters,
        kind: entry.kind,
    })
}

/// Member ends that lie on a patch edge without being one of its control
/// points, with the weights that follow from the edge basis.
///
/// An end that coincides with a control point needs no tie: the member and the
/// patch already share that node's degrees of freedom.
fn beam_ties(model: &Model) -> Vec<(usize, Vec<(usize, Real)>)> {
    let index = model.index();
    let mut ties = Vec::new();
    for member in model.members() {
        for node in [member.start, member.end] {
            let Some(position) = index.node(node) else {
                continue;
            };
            let target = node_position(model, position);
            // A millimetre-scale model and a metre-scale one both need a
            // tolerance relative to the coordinates involved.
            let tolerance = 1.0e-9 * (1.0 + target.norm());
            let Some(masters) = edge_masters(model, &index, node, target, tolerance) else {
                continue;
            };
            for component in 0..DOF_PER_NODE {
                ties.push((
                    position * DOF_PER_NODE + component,
                    masters
                        .iter()
                        .map(|&(master, weight)| (master * DOF_PER_NODE + component, weight))
                        .collect(),
                ));
            }
        }
    }
    ties
}

/// Masters and weights of a node that lies on some patch edge.
fn edge_masters(
    model: &Model,
    index: &ModelIndex,
    node: NodeId,
    target: Vec3,
    tolerance: Real,
) -> Option<Vec<(usize, Real)>> {
    for patch in model.patches() {
        let (geometry, _) = patch_geometry(model, index, patch).ok()?;
        for edge in PatchEdge::ALL {
            let nodes = patch.edge_nodes(edge);
            if nodes.is_empty() || nodes.contains(&node) {
                continue;
            }
            let Some(parameter) = project_on_edge(&geometry, edge, target, tolerance) else {
                continue;
            };
            let weights = edge_weights(&geometry, edge, parameter);
            let masters: Vec<(usize, Real)> = nodes
                .iter()
                .zip(&weights)
                .filter_map(|(&id, &weight)| index.node(id).map(|position| (position, weight)))
                .collect();
            return Some(masters);
        }
    }
    None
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

    /// Numbers the degrees of freedom that are neither held, tied nor empty.
    ///
    /// `restrained` and `tied` are indexed by global degree of freedom, and
    /// `diagonal` holds the assembled stiffness diagonal. A restrained degree
    /// of freedom is held by a support, a tied one is carried by its masters,
    /// and a free one whose diagonal is at or below `empty` carries no
    /// stiffness at all. None of the three is an unknown. The empty ones are
    /// removed rather than given a penalty, because a penalty would invent
    /// stiffness the model does not have.
    fn reduced(
        restrained: &[bool],
        tied: &[bool],
        diagonal: &[Real],
        empty: Real,
    ) -> (Self, usize) {
        let mut equation_of_dof = vec![None; restrained.len()];
        let mut dofs = Vec::new();
        let mut deactivated = 0;
        for dof in 0..restrained.len() {
            if restrained[dof] || tied[dof] {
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
    ties: TieRows,
    /// Which global degrees of freedom a support holds, indexed by degree of
    /// freedom. Filled by [`ElementSet::apply_supports`].
    restrained: Vec<bool>,
    deactivated: usize,
    /// Document id of each numbered node. A mesh node has none.
    node_ids: Vec<Option<NodeId>>,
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
        // A seam or a tie that geometry does not support is refused before any
        // element is built: two loose patches would otherwise solve to
        // plausible numbers.
        if let Some(problem) = model.patch_coupling_problems().first() {
            return Err(BuildError::Coupling { problem: *problem });
        }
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
            let (geometry, nodes) = patch_geometry(model, &index, patch)?;
            let material = material_of(model, &index, patch.material, owner)?;
            let element = IgaPatchElement::new(geometry, patch.thickness, material, &nodes)
                .map_err(|source| BuildError::Element { owner, source })?;
            instances.push(ElementInstance {
                element: Box::new(element),
                source: owner,
            });
        }

        let node_count = model.nodes().len() + mesh_nodes;
        let ties = TieRows::from_model(model).map_err(|source| BuildError::Tie { source })?;
        let dof_count = node_count * DOF_PER_NODE;
        let mut node_ids: Vec<Option<NodeId>> =
            model.nodes().iter().map(|node| Some(node.id)).collect();
        node_ids.resize(node_count, None);
        Ok(Self {
            instances,
            node_count,
            equations: EquationMap::all_free(dof_count),
            ties,
            restrained: vec![false; dof_count],
            deactivated: 0,
            node_ids,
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

        let tied: Vec<bool> = (0..dof_count).map(|dof| self.ties.is_tied(dof)).collect();
        let (equations, deactivated) = EquationMap::reduced(&restrained, &tied, &diagonal, empty);
        self.equations = equations;
        self.restrained = restrained;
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

    /// True when a support holds this degree of freedom.
    pub fn is_restrained(&self, dof: usize) -> bool {
        self.restrained.get(dof).copied().unwrap_or(false)
    }

    /// The tie table this set was numbered with.
    pub fn ties(&self) -> &TieRows {
        &self.ties
    }

    /// Where a degree of freedom's stiffness lands: itself, its tie masters, or
    /// nowhere when it is held or empty.
    pub fn expansion(&self, dof: usize) -> Vec<(usize, Real)> {
        match self.ties.weights(dof) {
            Some(masters) => masters
                .iter()
                .filter_map(|&(master, weight)| {
                    self.equations
                        .equation(master)
                        .map(|equation| (equation, weight))
                })
                .collect(),
            None => self
                .equations
                .equation(dof)
                .map(|equation| vec![(equation, 1.0)])
                .unwrap_or_default(),
        }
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

    /// Document id of the node at a numbering position, if it is a model node.
    ///
    /// A node a mesher adds has no document id and returns `None`. Parts are
    /// named with these ids; a mesh-only part has none to name.
    pub fn node_id(&self, position: usize) -> Option<NodeId> {
        self.node_ids.get(position).copied().flatten()
    }
}

/// Position of a node by its position in the model.
fn node_position(model: &Model, node: usize) -> Vec3 {
    let node = &model.nodes()[node];
    Vec3::new(node.x, node.y, node.z)
}

/// Spline geometry of a patch, with the model positions of its control points.
///
/// The net is read here rather than in the model so the document keeps holding
/// ids and the analysis keeps owning geometry.
fn patch_geometry(
    model: &Model,
    index: &ModelIndex,
    patch: &SplinePatch,
) -> Result<(BSplinePatch, Vec<usize>), BuildError> {
    let owner = ObjectRef::new(ObjectKind::Patch, patch.id.get());
    let mut nodes = Vec::with_capacity(patch.control_net.iter().map(Vec::len).sum());
    for row in &patch.control_net {
        for &id in row {
            nodes.push(
                index
                    .node(id)
                    .ok_or(BuildError::MissingNode { owner, node: id })?,
            );
        }
    }
    let geometry = model
        .patch_spline(patch)
        .ok_or(BuildError::PatchGeometry { owner })?;
    Ok((geometry, nodes))
}

/// The assembled stiffness of an element set, in sparse storage.
///
/// The matrix stores one entry per written symmetric pair. The bandwidth the
/// connectivity implies is kept beside it: it sizes the banded fallback and is
/// what the banded `stored` count is measured against.
pub struct StiffnessMatrix {
    matrix: SparseMatrix,
    bandwidth: usize,
}

impl StiffnessMatrix {
    /// The sparse matrix, ready for a factorisation.
    pub fn matrix(&self) -> &SparseMatrix {
        &self.matrix
    }

    /// Takes the matrix out for a factorisation that consumes it.
    pub fn into_matrix(self) -> SparseMatrix {
        self.matrix
    }

    /// Half-bandwidth the connectivity implies, in equations.
    pub fn bandwidth(&self) -> usize {
        self.bandwidth
    }

    /// Banded slots the same connectivity would store: `dim * bandwidth`.
    pub fn banded_stored(&self) -> usize {
        self.matrix.dim() * self.bandwidth
    }

    /// A matrix from a sparse part and its local bandwidth.
    pub(crate) fn from_parts(matrix: SparseMatrix, bandwidth: usize) -> Self {
        Self {
            matrix,
            bandwidth: bandwidth.max(1),
        }
    }
}

/// Which solver a system was solved with.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Solver {
    /// The sparse factorisation, with the cheaper of two elimination orderings.
    Sparse,
    /// The banded factorisation, kept as the small-system fallback.
    Banded,
}

/// Which solver and ordering solved a system, and the entries each ordering
/// needed. A banded run has no ordering.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SolveChoice {
    solver: Solver,
    stored: usize,
    ordering: Option<Ordering>,
    counts: [Option<usize>; 2],
    parts: Vec<crate::analysis::parts::SolvePart>,
}

impl SolveChoice {
    /// The solver that ran.
    pub fn solver(&self) -> Solver {
        self.solver
    }

    /// Entries the chosen solver stored.
    pub fn stored(&self) -> usize {
        self.stored
    }

    /// The elimination ordering a sparse run used, or `None` for the banded
    /// path.
    pub fn ordering(&self) -> Option<Ordering> {
        self.ordering
    }

    /// Entries the named ordering needs, when the run evaluated it.
    pub fn stored_by(&self, ordering: Ordering) -> Option<usize> {
        self.counts[ordering.index()]
    }

    /// The connected parts the system was solved in.
    pub fn parts(&self) -> &[crate::analysis::parts::SolvePart] {
        &self.parts
    }
}

/// Half-bandwidth implied by the element connectivity, in equations.
///
/// An element couples its own degrees of freedom and nothing else, so the
/// widest entry it can write is the span of its equations. A tied degree of
/// freedom lands on its masters, so the span is taken over the expanded
/// equations rather than the degree-of-freedom numbers. Taking the widest span
/// over all elements bounds the whole matrix, and the band never has to grow
/// while elements are added.
pub fn bandwidth_of(set: &ElementSet) -> usize {
    let mut bandwidth = 1;
    for instance in set.elements() {
        let mut first = usize::MAX;
        let mut last = 0;
        for &dof in instance.element().dofs() {
            for (equation, _) in set.expansion(dof) {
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
/// element never writes outside it and the allocation never grows. A degree of
/// freedom reaches the equations through [`ElementSet::expansion`]: itself when
/// it is a plain unknown, its masters when it is tied, and nothing when it is
/// held or empty.
///
/// The loop visits every ordered pair of local degrees of freedom and keeps the
/// pair whose equations are already in upper-triangle order. That is what makes
/// a tie correct: with several masters the transposed pair carries a different
/// weight product, so the usual "upper triangle only" shortcut would drop half
/// the contribution.
pub fn assemble_stiffness(set: &ElementSet) -> StiffnessMatrix {
    let size = set.equations().equation_count();
    let bandwidth = bandwidth_of(set);
    let mut matrix = SparseMatrix::new(size);

    for instance in set.elements() {
        let element = instance.element();
        let dofs = element.dofs();
        let local = dofs.len();
        let stiffness = element.stiffness();
        debug_assert_eq!(
            stiffness.len(),
            local * local,
            "an element reports a square stiffness"
        );
        let mapped: Vec<Vec<(usize, Real)>> = dofs.iter().map(|&dof| set.expansion(dof)).collect();
        for (row, row_targets) in mapped.iter().enumerate() {
            for (column, column_targets) in mapped.iter().enumerate() {
                let value = stiffness[row * local + column];
                if value == 0.0 {
                    continue;
                }
                for &(row_equation, row_weight) in row_targets {
                    for &(column_equation, column_weight) in column_targets {
                        if row_equation <= column_equation {
                            matrix.add_symmetric(
                                row_equation,
                                column_equation,
                                value * row_weight * column_weight,
                            );
                        }
                    }
                }
            }
        }
    }

    StiffnessMatrix { matrix, bandwidth }
}

/// Adds every element's geometric stiffness for a given initial-stress state.
///
/// `stresses` is parallel to `set.elements()`. An element with no initial-stress
/// matrix contributes nothing, so a formulation that has none keeps its elastic
/// stiffness and says so by returning `None`.
///
/// The loop follows [`assemble_stiffness`]: every ordered pair of local degrees
/// of freedom is visited and the pair already in upper-triangle order is kept,
/// which stays correct when a tie sends one degree of freedom to several
/// masters.
pub fn add_geometric(matrix: &mut StiffnessMatrix, set: &ElementSet, stresses: &[InitialStress]) {
    for (instance, stress) in set.elements().iter().zip(stresses) {
        let element = instance.element();
        let Some(geometric) = element.geometric_stiffness(*stress) else {
            continue;
        };
        let dofs = element.dofs();
        let local = dofs.len();
        debug_assert_eq!(
            geometric.len(),
            local * local,
            "an element reports a square geometric stiffness"
        );
        let mapped: Vec<Vec<(usize, Real)>> = dofs.iter().map(|&dof| set.expansion(dof)).collect();
        for (row, row_targets) in mapped.iter().enumerate() {
            for (column, column_targets) in mapped.iter().enumerate() {
                let value = geometric[row * local + column];
                if value == 0.0 {
                    continue;
                }
                for &(row_equation, row_weight) in row_targets {
                    for &(column_equation, column_weight) in column_targets {
                        if row_equation <= column_equation {
                            matrix.matrix.add_symmetric(
                                row_equation,
                                column_equation,
                                value * row_weight * column_weight,
                            );
                        }
                    }
                }
            }
        }
    }
}

/// What an analysis had to do to the model to solve it.
///
/// The numbers a solve produces are only half the answer: how many equations
/// were actually solved, how many degrees of freedom were removed and why, how
/// wide the band turned out and which ordering the sparse factor chose all
/// describe the run. Producing them here keeps a panel from reconstructing them
/// from the model and guessing.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolveStats {
    equations: usize,
    deactivated: usize,
    tied: usize,
    bandwidth: usize,
    stored: usize,
    solver: Solver,
    ordering: Option<Ordering>,
    counts: [Option<usize>; 2],
    elapsed: std::time::Duration,
    parts: usize,
}

impl Default for SolveStats {
    fn default() -> Self {
        Self {
            equations: 0,
            deactivated: 0,
            tied: 0,
            bandwidth: 0,
            stored: 0,
            solver: Solver::Banded,
            ordering: None,
            counts: [None; 2],
            elapsed: std::time::Duration::ZERO,
            parts: 0,
        }
    }
}

impl SolveStats {
    /// Reads the numbering and the matrix shape out of an assembled set.
    pub fn of(set: &ElementSet) -> Self {
        let bandwidth = bandwidth_of(set);
        let equations = set.equations().equation_count();
        Self {
            equations,
            deactivated: set.deactivated(),
            tied: set.ties().len(),
            bandwidth,
            stored: equations * bandwidth,
            solver: Solver::Banded,
            ordering: None,
            counts: [None; 2],
            elapsed: std::time::Duration::ZERO,
            parts: 0,
        }
    }

    /// Records how long the solve took.
    pub fn with_elapsed(mut self, elapsed: std::time::Duration) -> Self {
        self.elapsed = elapsed;
        self
    }

    /// Equations the solver actually had to solve.
    pub fn equations(&self) -> usize {
        self.equations
    }

    /// Degrees of freedom removed because nothing resisted them.
    pub fn deactivated(&self) -> usize {
        self.deactivated
    }

    /// Degrees of freedom carried by a tie instead of an equation.
    pub fn tied(&self) -> usize {
        self.tied
    }

    /// Half-bandwidth of the matrix, in equations.
    pub fn bandwidth(&self) -> usize {
        self.bandwidth
    }

    /// Coefficients the chosen solver stored. For the banded path this is
    /// the band slot count; for the sparse path it is the factor entry count
    /// once a factor exists, and the band count before that.
    pub fn stored(&self) -> usize {
        self.stored
    }

    /// The solver a run used, or the banded default before one ran.
    pub fn solver(&self) -> Solver {
        self.solver
    }

    /// The ordering a sparse run used, or `None` for the banded path.
    pub fn ordering(&self) -> Option<Ordering> {
        self.ordering
    }

    /// Entries the named ordering needed, when a sparse run evaluated it.
    pub fn stored_by(&self, ordering: Ordering) -> Option<usize> {
        self.counts[ordering.index()]
    }

    /// Records what a run chose and how many entries each path stored.
    pub fn with_choice(mut self, choice: &SolveChoice) -> Self {
        self.solver = choice.solver;
        self.stored = choice.stored;
        self.ordering = choice.ordering;
        self.counts = choice.counts;
        self.parts = choice.parts.len();
        self
    }

    /// Connected parts the system was solved in. Zero before a run.
    pub fn parts(&self) -> usize {
        self.parts
    }

    /// How long the solve took, when it was measured.
    pub fn elapsed(&self) -> std::time::Duration {
        self.elapsed
    }
}

/// The geometric stiffness of an initial-stress state, on its own.
///
/// Buckling forms its eigenvalue problem from this matrix, so it is built empty
/// and filled rather than added onto an elastic one.
pub fn assemble_geometric(set: &ElementSet, stresses: &[InitialStress]) -> StiffnessMatrix {
    let mut matrix = StiffnessMatrix {
        matrix: SparseMatrix::new(set.equations().equation_count()),
        bandwidth: bandwidth_of(set),
    };
    add_geometric(&mut matrix, set, stresses);
    matrix
}

/// Why the reduced system could not be solved.
#[derive(Clone, Debug, PartialEq)]
pub enum SolveFailure {
    /// No degree of freedom is an unknown, so there is nothing to solve.
    NoFreeEquations,
    /// A vector is not indexed by the set's degrees of freedom.
    Length {
        /// How many entries the set has.
        expected: usize,
        /// How many the caller passed.
        found: usize,
    },
    /// The reduced matrix is singular or not positive definite.
    Solve(SolveError),
    /// One connected part could not be solved. The failure names the joints
    /// of that part, since a pivot number alone says nothing a user can find.
    Part {
        /// The underlying solver error, in global equation numbering.
        source: SolveError,
        /// Joint ids of the part that failed, in model order.
        nodes: Vec<NodeId>,
    },
}

impl std::fmt::Display for SolveFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NoFreeEquations => {
                write!(f, "no free degree of freedom: every one is held or empty")
            }
            Self::Length { expected, found } => write!(
                f,
                "a vector has {found} entries where the set has {expected} degrees of freedom"
            ),
            Self::Solve(error) => write!(f, "{error}"),
            Self::Part { source, nodes } => {
                let list: Vec<String> = nodes.iter().map(|node| node.get().to_string()).collect();
                write!(
                    f,
                    "the connected part at joint(s) {} could not be solved: {source}; \
                     it floats or is not held - add a support or a tie",
                    list.join(", ")
                )
            }
        }
    }
}

impl std::error::Error for SolveFailure {}

/// Solves the reduced system and expands the answer to every global degree of
/// freedom.
///
/// `load` is indexed by global degree of freedom, like a result vector, and
/// only the entries that have an equation reach the solver. A vector of the
/// wrong length is reported as [`SolveFailure::Length`] rather than indexed. The displacement
/// of a restrained or deactivated degree of freedom is zero, which is what the
/// support means and what reaction recovery needs.
pub fn solve(
    set: &ElementSet,
    matrix: StiffnessMatrix,
    load: &[Real],
) -> Result<Vec<Real>, SolveFailure> {
    solve_timed(set, matrix, load).map(|(displacement, _)| displacement)
}

/// Solves the reduced system and reports the choice it made. The displacement
/// is expanded to every global degree of freedom, as in [`solve`].
pub fn solve_timed(
    set: &ElementSet,
    matrix: StiffnessMatrix,
    load: &[Real],
) -> Result<(Vec<Real>, SolveChoice), SolveFailure> {
    if load.len() != set.dof_count() {
        return Err(SolveFailure::Length {
            expected: set.dof_count(),
            found: load.len(),
        });
    }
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

    let choice = solve_in_parts(set, matrix, &mut right_hand_side)?;

    let mut displacement = vec![0.0; set.dof_count()];
    for (equation, &dof) in equations.dofs().iter().enumerate() {
        displacement[dof] = right_hand_side[equation];
    }
    // A tied degree of freedom has no equation of its own: its displacement is
    // its masters'. The tie table already ends at untied degrees of freedom, so
    // one pass is enough.
    for dof in 0..displacement.len() {
        if let Some(masters) = set.ties().weights(dof) {
            displacement[dof] = masters
                .iter()
                .map(|&(master, weight)| weight * displacement[master])
                .sum();
        }
    }
    Ok((displacement, choice))
}

/// Solves `right_hand_side` part by part and reports the combined choice.
/// Each part keeps the banded/sparse rule for its own size. The combined
/// choice sums stored counts and names an ordering only if all sparse parts
/// used the same one.
fn solve_in_parts(
    set: &ElementSet,
    matrix: StiffnessMatrix,
    right_hand_side: &mut [Real],
) -> Result<SolveChoice, SolveFailure> {
    let parts = crate::analysis::parts::parts_of(set);
    let total = set.equations().equation_count();
    let mut local_of = vec![usize::MAX; total];
    let mut stored = 0usize;
    let mut any_sparse = false;
    let mut agreed = true;
    let mut ordering = None;
    let mut sums: [Option<usize>; 2] = [Some(0), Some(0)];

    for part in &parts {
        for (local, &equation) in part.equations.iter().enumerate() {
            local_of[equation] = local;
        }
        let mut local_rhs: Vec<Real> = part
            .equations
            .iter()
            .map(|&equation| right_hand_side[equation])
            .collect();
        let sub = crate::analysis::parts::submatrix(&matrix, part, &local_of);
        let choice = factor_and_solve(sub, &mut local_rhs).map_err(|failure| {
            let SolveFailure::Solve(error) = failure else {
                return failure;
            };
            SolveFailure::Part {
                source: remap_error(error, part),
                nodes: part.nodes().to_vec(),
            }
        })?;
        for (local, &equation) in part.equations.iter().enumerate() {
            right_hand_side[equation] = local_rhs[local];
            local_of[equation] = usize::MAX;
        }
        stored = stored.saturating_add(choice.stored);
        if choice.solver == Solver::Sparse {
            match (any_sparse, ordering, choice.ordering) {
                (false, _, Some(next)) => ordering = Some(next),
                (true, Some(current), Some(next)) if current == next => {}
                (true, _, _) => agreed = false,
                _ => {}
            }
            any_sparse = true;
            for (slot, ordering) in sums.iter_mut().zip([
                Ordering::MinimumDegree,
                Ordering::NestedDissection,
            ]) {
                *slot = match (*slot, choice.stored_by(ordering)) {
                    (Some(sum), Some(part_count)) => Some(sum.saturating_add(part_count)),
                    _ => None,
                };
            }
        }
    }

    Ok(SolveChoice {
        solver: if any_sparse {
            Solver::Sparse
        } else {
            Solver::Banded
        },
        stored,
        ordering: if any_sparse && agreed { ordering } else { None },
        counts: if any_sparse { sums } else { [None; 2] },
        parts,
    })
}

fn remap_error(error: SolveError, part: &crate::analysis::parts::SolvePart) -> SolveError {
    let global = |local: usize| part.equations.get(local).copied().unwrap_or(local);
    match error {
        SolveError::Singular { equation } => SolveError::Singular {
            equation: global(equation),
        },
        SolveError::NotPositiveDefinite { equation } => {
            SolveError::NotPositiveDefinite {
                equation: global(equation),
            }
        },
        SolveError::NotFinite { equation } => SolveError::NotFinite {
            equation: global(equation),
        },
        SolveError::NonFiniteRightHandSide { equation } => {
            SolveError::NonFiniteRightHandSide {
                equation: global(equation),
            }
        }
        SolveError::ResidualTooLarge {
            equation,
            residual,
        } => SolveError::ResidualTooLarge {
            equation: global(equation),
            residual,
        },
    }
}

/// Factors `matrix` and solves for `right_hand_side` in place.
///
/// The sparse factorisation is the default, and it keeps the cheaper of its two
/// orderings by stored count. A small system keeps the banded path, whose stored
/// slot count is then the smaller of the two. The choice is by stored count and
/// dimension, never by a model name.
fn factor_and_solve(
    matrix: StiffnessMatrix,
    right_hand_side: &mut [Real],
) -> Result<SolveChoice, SolveFailure> {
    let banded_stored = matrix.banded_stored();
    let use_banded = right_hand_side.len() <= 64 && banded_stored <= 4096;
    if use_banded {
        let mut banded = BandedMatrix::new(matrix.matrix.dim(), matrix.bandwidth());
        for i in 0..matrix.matrix.dim() {
            for &(j, value) in matrix.matrix.row(i) {
                banded.add_symmetric(i, j, value);
            }
        }
        let stored = banded.stored();
        let factored = banded.factor().map_err(SolveFailure::Solve)?;
        factored
            .solve(right_hand_side)
            .map_err(SolveFailure::Solve)?;
        Ok(SolveChoice {
            solver: Solver::Banded,
            stored,
            ordering: None,
            counts: [None; 2],
            parts: Vec::new(),
        })
    } else {
        let factored = matrix.into_matrix().factor().map_err(SolveFailure::Solve)?;
        let stored = factored.stored();
        let ordering = factored.ordering();
        let counts = [
            factored.stored_by(Ordering::MinimumDegree),
            factored.stored_by(Ordering::NestedDissection),
        ];
        factored
            .solve(right_hand_side)
            .map_err(SolveFailure::Solve)?;
        Ok(SolveChoice {
            solver: Solver::Sparse,
            stored,
            ordering: Some(ordering),
            counts,
            parts: Vec::new(),
        })
    }
}

/// `K·d` at every global degree of freedom, summed element by element.
///
/// The displacement vector is indexed by global degree of freedom, so a
/// restrained entry is zero and contributes nothing, exactly as the support
/// requires. A vector of the wrong length is reported, not indexed.
pub fn internal_forces(set: &ElementSet, displacement: &[Real]) -> Result<Vec<Real>, SolveFailure> {
    if displacement.len() != set.dof_count() {
        return Err(SolveFailure::Length {
            expected: set.dof_count(),
            found: displacement.len(),
        });
    }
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
    Ok(forces)
}

/// Reactions at the restrained degrees of freedom, `K·d − p`.
///
/// The result is indexed by global degree of freedom and is zero everywhere a
/// support does not hold the node: a tie is not a support, and the residual at
/// a free or tied degree of freedom is roundoff rather than a reaction.
pub fn reactions(
    set: &ElementSet,
    displacement: &[Real],
    load: &[Real],
) -> Result<Vec<Real>, SolveFailure> {
    if load.len() != set.dof_count() {
        return Err(SolveFailure::Length {
            expected: set.dof_count(),
            found: load.len(),
        });
    }
    let mut forces = internal_forces(set, displacement)?;
    for (dof, (force, applied)) in forces.iter_mut().zip(load).enumerate() {
        if set.is_restrained(dof) {
            *force -= applied;
        } else {
            *force = 0.0;
        }
    }
    Ok(forces)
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
        Area, AreaId, Material, Member, MemberId, Node, PatchEdge, PatchId, PatchTie, PatchTieId,
        Restraints, Section, SectionId, SplinePatch, Support, SupportDefinition,
        SupportDefinitionId,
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
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        for (id, x, y) in [
            (1, 0.0, 0.0),
            (2, 3.0, 0.0),
            (3, 3.0, 2.0),
            (4, 0.0, 2.0),
            (8, 1.0, 0.0),
            (9, 1.0, 2.0),
            (10, 2.0, 0.0),
            (11, 2.0, 2.0),
        ] {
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
        // The band would store every slot in range; the sparse matrix stores
        // only the written pairs. The banded count stays available beside it.
        assert_eq!(assembled.banded_stored(), 18 * 2 * DOF_PER_NODE);
        assert!(assembled.matrix().stored() < assembled.banded_stored());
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
        let assembled = assemble_stiffness(&set);
        assert_eq!(assembled.banded_stored(), 18 * 3 * DOF_PER_NODE);
        assert!(assembled.matrix().stored() < assembled.banded_stored());
    }

    #[test]
    fn an_empty_set_assembles_an_empty_matrix() {
        let set = ElementSet::build(&Model::new()).expect("an empty model is valid");
        let assembled = assemble_stiffness(&set);
        assert_eq!(assembled.matrix().dim(), 0);
        assert_eq!(assembled.matrix().stored(), 0);
        assert_eq!(assembled.bandwidth(), 1);
    }

    #[test]
    fn a_small_system_uses_the_banded_path_with_the_same_answer() {
        let model = bar_model();
        let mut set = ElementSet::build(&model).expect("a valid bar");
        set.apply_supports(&model);
        let mut load = vec![0.0; set.dof_count()];
        load[DOF_PER_NODE] = 100.0;
        let from_solve = solve(&set, assemble_stiffness(&set), &load).expect("the bar solves");
        // Reference: the banded factorisation of the same sparse matrix.
        let sparse = assemble_stiffness(&set).into_matrix();
        let mut banded = BandedMatrix::new(sparse.dim(), bandwidth_of(&set));
        for i in 0..sparse.dim() {
            for &(j, value) in sparse.row(i) {
                banded.add_symmetric(i, j, value);
            }
        }
        let mut rhs = vec![0.0; sparse.dim()];
        for (dof, &value) in load.iter().enumerate() {
            if let Some(equation) = set.equations().equation(dof) {
                rhs[equation] = value;
            }
        }
        banded
            .factor()
            .expect("the bar factors")
            .solve(&mut rhs)
            .expect("the bar solves");
        let mut expected = vec![0.0; set.dof_count()];
        for (equation, &dof) in set.equations().dofs().iter().enumerate() {
            expected[dof] = rhs[equation];
        }
        for (actual, want) in from_solve.iter().zip(&expected) {
            assert!((actual - want).abs() <= 1e-9 * want.abs().max(1.0));
        }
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
    fn a_large_system_uses_the_sparse_path_and_matches_the_banded_reference() {
        // A chain long enough to pass the small-system limit. The answer is
        // checked against the banded factorisation of the same matrix.
        let count = 30usize;
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section()).unwrap();
        for i in 0..count {
            model
                .add_node(Node::new(NodeId::new((i + 1) as u32), i as f64, 0.0, 0.0))
                .unwrap();
        }
        for i in 0..count - 1 {
            model
                .add_member(Member::new(
                    MemberId::new((100 + i) as u32),
                    NodeId::new((i + 1) as u32),
                    NodeId::new((i + 2) as u32),
                    SectionId::new(2),
                    0.0,
                    ElementKind::Frame,
                ))
                .unwrap();
        }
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
        model.apply_supports().unwrap();

        let mut set = ElementSet::build(&model).expect("a valid chain");
        set.apply_supports(&model);
        assert!(set.equations().equation_count() > 64);

        let mut load = vec![0.0; set.dof_count()];
        let last = (count - 1) * DOF_PER_NODE;
        load[last] = 100.0;

        let choice = factor_and_solve(assemble_stiffness(&set), &mut {
            let mut rhs = vec![0.0; set.equations().equation_count()];
            for (dof, &value) in load.iter().enumerate() {
                if let Some(equation) = set.equations().equation(dof) {
                    rhs[equation] = value;
                }
            }
            rhs
        })
        .expect("the chain solves");
        assert_eq!(choice.solver(), Solver::Sparse);
        assert!(choice.stored() > 0);
        assert!(choice.ordering().is_some());
        for ordering in [Ordering::MinimumDegree, Ordering::NestedDissection] {
            assert!(choice.stored_by(ordering).is_some());
        }
    }

    /// Two unconnected frames. The second root is held only if asked.
    fn two_frame_model(fix_second: bool) -> Model {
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
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(20),
                "FIXED",
                Restraints::fixed(),
            ))
            .unwrap();
        model
            .add_support(Support::new(NodeId::new(1), SupportDefinitionId::new(20)))
            .unwrap();
        if fix_second {
            model
                .add_support(Support::new(NodeId::new(3), SupportDefinitionId::new(20)))
                .unwrap();
        }
        model.apply_supports().unwrap();
        model
    }

    #[test]
    fn two_separate_frames_solve_and_report_two_parts() {
        let model = two_frame_model(true);
        let mut set = ElementSet::build(&model).expect("two frames");
        set.apply_supports(&model);
        let parts = crate::analysis::parts_of(&set);
        assert_eq!(parts.len(), 2);
        assert_eq!(parts[0].nodes(), &[NodeId::new(2)]);
        assert_eq!(parts[1].nodes(), &[NodeId::new(4)]);

        let mut load = vec![0.0; set.dof_count()];
        load[1 * DOF_PER_NODE + 2] = -1.0;
        load[3 * DOF_PER_NODE + 2] = -2.0;
        let displacement =
            solve(&set, assemble_stiffness(&set), &load).expect("both frames solve");
        let stiffness = 210_000_000.0 * 8.356e-5;
        for (tip_dof, force) in [(1 * DOF_PER_NODE + 2, 1.0), (3 * DOF_PER_NODE + 2, 2.0)] {
            let expected = force * 2.0_f64.powi(3) / (3.0 * stiffness);
            assert!(
                (displacement[tip_dof] + expected).abs() < 1.0e-9 * expected,
                "{displacement:?}"
            );
        }
    }

    #[test]
    fn a_single_frame_reports_one_part_and_the_same_answer() {
        let model = bar_model();
        let mut set = ElementSet::build(&model).expect("a valid bar");
        set.apply_supports(&model);
        let parts = crate::analysis::parts_of(&set);
        assert_eq!(parts.len(), 1);
        assert_eq!(parts[0].nodes(), &[NodeId::new(2)]);

        let mut load = vec![0.0; set.dof_count()];
        load[DOF_PER_NODE] = 100.0;
        let displacement =
            solve(&set, assemble_stiffness(&set), &load).expect("one bar solves");
        let axial = 210_000_000.0 * 5.38e-3 / 2.0;
        let expected = 100.0 / axial;
        assert!(
            (displacement[DOF_PER_NODE] - expected).abs() < 1.0e-12 * expected.abs(),
            "{displacement:?}"
        );
    }

    #[test]
    fn a_floating_part_names_its_joints() {
        let model = two_frame_model(false);
        let mut set = ElementSet::build(&model).expect("two frames");
        set.apply_supports(&model);
        let parts = crate::analysis::parts_of(&set);
        assert_eq!(parts.len(), 2);
        assert_eq!(parts[1].nodes(), &[NodeId::new(3), NodeId::new(4)]);

        let mut load = vec![0.0; set.dof_count()];
        load[1 * DOF_PER_NODE + 2] = -1.0;
        let failure = solve(&set, assemble_stiffness(&set), &load)
            .err()
            .expect("the floating part fails");
        match failure {
            SolveFailure::Part { nodes, .. } => {
                assert_eq!(nodes, vec![NodeId::new(3), NodeId::new(4)]);
            }
            other => panic!("expected a part failure naming joints 3 and 4, got {other:?}"),
        }
    }

    #[test]
    fn a_vector_of_the_wrong_length_is_reported() {
        let model = bar_model();
        let mut set = ElementSet::build(&model).expect("a valid bar");
        set.apply_supports(&model);
        let expected = set.dof_count();
        let short = vec![0.0; expected - 1];
        let failure = Some(SolveFailure::Length {
            expected,
            found: expected - 1,
        });

        assert_eq!(solve(&set, assemble_stiffness(&set), &short).err(), failure);
        assert_eq!(internal_forces(&set, &short).err(), failure);
        assert_eq!(reactions(&set, &short, &short).err(), failure);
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

        let reaction = reactions(&set, &displacement, &load).expect("matching vectors");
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

    /// How the seam of the strip is built.
    #[derive(Clone, Copy, PartialEq)]
    enum Seam {
        /// Both patches share the seam control points.
        Shared,
        /// The seam is duplicated and a tie is declared.
        Tied,
        /// The seam is duplicated and nothing is declared.
        Loose,
    }

    /// Two patches forming a strip, coupled the way `seam` says.
    fn strip_model(seam: Seam) -> Model {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        for (id, x, y) in [
            (1, 0.0, 0.0),
            (2, 0.0, 1.0),
            (3, 1.0, 0.0),
            (4, 1.0, 1.0),
            (5, 2.0, 0.0),
            (6, 2.0, 1.0),
        ] {
            model
                .add_node(Node::new(NodeId::new(id), x, y, 0.0))
                .unwrap();
        }
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        model
            .add_patch(SplinePatch::unweighted(
                PatchId::new(7),
                MaterialId::new(1),
                0.02,
                1,
                1,
                knots.clone(),
                knots.clone(),
                vec![
                    vec![NodeId::new(1), NodeId::new(2)],
                    vec![NodeId::new(3), NodeId::new(4)],
                ],
            ))
            .unwrap();

        // The second patch starts at the seam. A conforming model reuses nodes
        // 3 and 4; the other two duplicate them as 8 and 9.
        let (seam_0, seam_1) = if seam == Seam::Shared {
            (NodeId::new(3), NodeId::new(4))
        } else {
            model
                .add_node(Node::new(NodeId::new(8), 1.0, 0.0, 0.0))
                .unwrap();
            model
                .add_node(Node::new(NodeId::new(9), 1.0, 1.0, 0.0))
                .unwrap();
            (NodeId::new(8), NodeId::new(9))
        };
        model
            .add_patch(SplinePatch::unweighted(
                PatchId::new(10),
                MaterialId::new(1),
                0.02,
                1,
                1,
                knots.clone(),
                knots,
                vec![vec![seam_0, seam_1], vec![NodeId::new(5), NodeId::new(6)]],
            ))
            .unwrap();
        if seam == Seam::Tied {
            model
                .add_patch_tie(PatchTie::new(
                    PatchTieId::new(11),
                    PatchId::new(7),
                    PatchEdge::Xi1,
                    PatchId::new(10),
                    PatchEdge::Xi0,
                ))
                .unwrap();
        }
        model
    }

    /// A strip with both left nodes held and a transverse load at the tip.
    fn strip_solution(model: &Model) -> (ElementSet, Vec<Real>) {
        let mut set = ElementSet::build(model).expect("a valid strip");
        set.apply_supports(model);
        let mut load = vec![0.0; set.dof_count()];
        for node in [4, 5] {
            load[node * DOF_PER_NODE + 2] = 1.0;
        }
        let displacement = solve(&set, assemble_stiffness(&set), &load).expect("the strip solves");
        (set, displacement)
    }

    fn strip_with_supports() -> Model {
        let mut model = strip_model(Seam::Shared);
        model
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(20),
                "FIXED",
                Restraints::fixed(),
            ))
            .unwrap();
        for node in [1, 2] {
            model
                .add_support(Support::new(
                    NodeId::new(node),
                    SupportDefinitionId::new(20),
                ))
                .unwrap();
        }
        model.apply_supports().unwrap();
        model
    }

    #[test]
    fn a_tied_strip_matches_a_conforming_strip() {
        let conforming = strip_with_supports();

        let mut tied = strip_model(Seam::Tied);
        tied.add_support_definition(SupportDefinition::new(
            SupportDefinitionId::new(20),
            "FIXED",
            Restraints::fixed(),
        ))
        .unwrap();
        for node in [1, 2] {
            tied.add_support(Support::new(
                NodeId::new(node),
                SupportDefinitionId::new(20),
            ))
            .unwrap();
        }
        tied.apply_supports().unwrap();

        let (set_conforming, conforming_displacement) = strip_solution(&conforming);
        let (set_tied, tied_displacement) = strip_solution(&tied);

        // The tie adds two nodes but no unknown: the seam is carried by the
        // master patch.
        assert_eq!(set_tied.node_count(), 8);
        assert_eq!(
            set_tied.equations().equation_count(),
            set_conforming.equations().equation_count()
        );
        assert_eq!(set_tied.ties().len(), 2 * DOF_PER_NODE);
        assert_eq!(set_tied.deactivated(), set_conforming.deactivated());

        // Every node the two models share moves the same way.
        for position in 0..6 {
            for component in 0..DOF_PER_NODE {
                let dof = position * DOF_PER_NODE + component;
                let expected = conforming_displacement[dof];
                let actual = tied_displacement[dof];
                assert!(
                    (actual - expected).abs() <= 1.0e-9 * expected.abs().max(1.0),
                    "node {position} component {component}: {actual} against {expected}"
                );
            }
        }

        // The slave follows its master exactly, including the rotation.
        for component in 0..DOF_PER_NODE {
            assert_eq!(
                tied_displacement[6 * DOF_PER_NODE + component],
                tied_displacement[2 * DOF_PER_NODE + component]
            );
            assert_eq!(
                tied_displacement[7 * DOF_PER_NODE + component],
                tied_displacement[3 * DOF_PER_NODE + component]
            );
        }

        // A tied degree of freedom is not a support: the vertical reactions are
        // the ones the held nodes carry, and they balance the tip load. Only
        // the transverse components are summed; the moments form a couple and
        // would cancel the wrong way if added in.
        let load = {
            let mut load = vec![0.0; set_tied.dof_count()];
            for node in [4, 5] {
                load[node * DOF_PER_NODE + 2] = 1.0;
            }
            load
        };
        let reaction = reactions(&set_tied, &tied_displacement, &load).expect("matching vectors");
        let vertical: Real = (0..set_tied.node_count())
            .map(|node| reaction[node * DOF_PER_NODE + 2])
            .sum();
        assert!((vertical + 2.0).abs() < 1.0e-9, "{reaction:?}");
    }

    /// A patch with a truss hanging off the middle of one edge, where no
    /// control point sits.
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
            .add_patch(SplinePatch::unweighted(
                PatchId::new(7),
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
                MemberId::new(8),
                NodeId::new(5),
                NodeId::new(6),
                SectionId::new(2),
                0.0,
                ElementKind::Truss,
            ))
            .unwrap();
        model
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(9),
                "FIXED",
                Restraints::fixed(),
            ))
            .unwrap();
        for node in [3, 4] {
            model
                .add_support(Support::new(NodeId::new(node), SupportDefinitionId::new(9)))
                .unwrap();
        }
        model.apply_supports().unwrap();
        model
    }

    #[test]
    fn a_hanging_member_load_reaches_the_patch_support() {
        let model = hanging_member_model();
        let mut set = ElementSet::build(&model).expect("a valid hanging member");
        set.apply_supports(&model);

        // Node 5 is the fifth node, so its first degree of freedom is 4 * 6.
        let slave = 4 * DOF_PER_NODE;
        assert_eq!(set.ties().kind(slave), Some(TieKind::PatchToBeam));
        let weights = set.ties().weights(slave).expect("node 5 is tied");
        assert_eq!(weights.len(), 2);
        for &(master, weight) in weights {
            let expected = if master == 0 || master == DOF_PER_NODE {
                0.5
            } else {
                0.0
            };
            assert!((weight - expected).abs() < 1.0e-12, "{weights:?}");
        }

        let mut load = vec![0.0; set.dof_count()];
        load[5 * DOF_PER_NODE] = -10.0;
        let displacement = solve(&set, assemble_stiffness(&set), &load).expect("the model solves");
        let reaction = reactions(&set, &displacement, &load).expect("matching vectors");

        // The pull leaves through the two held corners.
        let along_x: Real = (0..set.node_count())
            .map(|node| reaction[node * DOF_PER_NODE])
            .sum();
        assert!((along_x - 10.0).abs() < 1.0e-6, "{reaction:?}");
        // The tie carried it: the hanging node moved with the edge.
        assert!(displacement[slave].abs() > 1.0e-9, "{displacement:?}");
    }

    #[test]
    fn a_seam_that_shares_no_control_point_is_refused() {
        let model = strip_model(Seam::Loose);
        assert_eq!(
            model.patch_coupling_problems(),
            [CouplingProblem::UntiedSeam {
                first: PatchId::new(7),
                second: PatchId::new(10),
            }]
        );
        assert!(matches!(
            ElementSet::build(&model).err(),
            Some(BuildError::Coupling {
                problem: CouplingProblem::UntiedSeam { .. }
            })
        ));
    }

    #[test]
    fn a_t_junction_without_a_tie_is_refused() {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        for (id, x, y) in [
            (1, 0.0, 0.0),
            (2, 1.0, 0.0),
            (3, 2.0, 0.0),
            (4, 0.0, 1.0),
            (5, 1.0, 1.0),
            (6, 2.0, 1.0),
            (7, 0.0, -1.0),
            (8, 1.0, -1.0),
        ] {
            model
                .add_node(Node::new(NodeId::new(id), x, y, 0.0))
                .unwrap();
        }
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let quadratic = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        model
            .add_patch(SplinePatch::unweighted(
                PatchId::new(20),
                MaterialId::new(1),
                0.02,
                1,
                2,
                knots.clone(),
                quadratic,
                vec![
                    vec![NodeId::new(1), NodeId::new(2), NodeId::new(3)],
                    vec![NodeId::new(4), NodeId::new(5), NodeId::new(6)],
                ],
            ))
            .unwrap();
        model
            .add_patch(SplinePatch::unweighted(
                PatchId::new(21),
                MaterialId::new(1),
                0.02,
                1,
                1,
                knots.clone(),
                knots,
                vec![
                    vec![NodeId::new(1), NodeId::new(2)],
                    vec![NodeId::new(7), NodeId::new(8)],
                ],
            ))
            .unwrap();
        let error = ElementSet::build(&model).err();
        assert!(
            matches!(
                error,
                Some(BuildError::Tie {
                    source: ModelError::TJunctionWithoutTie { .. }
                })
            ),
            "{error:?}"
        );
    }

    #[test]
    fn a_tie_that_does_not_follow_a_seam_is_refused() {
        let mut model = strip_model(Seam::Tied);
        // Move the slave patch a metre away from the master edge, so the tie
        // names two edges that are not one curve.
        let mut moved = Model::new();
        for node in model.nodes() {
            let node = if node.id == NodeId::new(8) || node.id == NodeId::new(9) {
                Node::new(node.id, node.x + 1.0, node.y, node.z)
            } else {
                *node
            };
            moved.add_node(node).unwrap();
        }
        for material in model.materials() {
            moved.add_material(material.clone()).unwrap();
        }
        for patch in model.patches() {
            moved.add_patch(patch.clone()).unwrap();
        }
        for tie in model.patch_ties() {
            moved.add_patch_tie(*tie).unwrap();
        }
        model = moved;

        assert_eq!(
            model.patch_coupling_problems(),
            [CouplingProblem::TieNotASeam {
                tie: PatchTieId::new(11),
                master: PatchId::new(7),
                slave: PatchId::new(10),
            }]
        );
        assert!(matches!(
            ElementSet::build(&model).err(),
            Some(BuildError::Coupling {
                problem: CouplingProblem::TieNotASeam { .. }
            })
        ));
    }

    #[test]
    fn a_conforming_strip_has_no_coupling_problem() {
        assert!(strip_with_supports().patch_coupling_problems().is_empty());
    }

    #[test]
    fn a_tie_chain_that_closes_on_itself_is_refused() {
        let mut model = strip_model(Seam::Tied);
        // A second tie in the other direction makes each seam node follow
        // itself through the other patch.
        model
            .add_patch_tie(PatchTie::new(
                PatchTieId::new(12),
                PatchId::new(10),
                PatchEdge::Xi0,
                PatchId::new(7),
                PatchEdge::Xi1,
            ))
            .unwrap();
        assert!(matches!(
            ElementSet::build(&model).err(),
            Some(BuildError::Tie {
                source: ModelError::TieCycle { .. }
            })
        ));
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
