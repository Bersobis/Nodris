//! Structural analysis kernel for Nodris.
//!
//! The crate holds the numerical kernel, the model schema, the element
//! formulations and the analysis pipeline. It depends on no other workspace
//! crate. The command line, the scene and the desktop application are written
//! against it.
//!
//! The first module is [`math`]: vectors, matrices and banded storage.
//! [`units`] is the one place where section tables and material strengths
//! cross into analysis units. [`model`] holds the entities those values
//! describe, with stable ids. [`element`] is the formulation contract built
//! on that model and maths, including the one six-DOF-per-node order.
//! [`spline`] holds the B-spline spaces and patch geometry that the
//! isogeometric elements build on. [`analysis`] turns the model into elements
//! and numbers the equations. [`tie`] holds the mortar projection that joins
//! two differently refined patch edges.
//!
//! The solver's guarantees and limits are recorded in
//! `docs/SOLVER-GUARANTEES.md` at the workspace root.
//!
//! Nodris is a rebuild of Stodola, reconstructed from a plan that numbers its
//! commits, `P0-02` and so on. Those ids refer to the plan.

pub mod analysis;
pub mod design;
pub mod element;
pub mod math;
pub mod model;
pub mod modeling;
pub mod section;
pub mod spline;
pub mod steel;
pub mod tie;
pub mod units;

pub use analysis::{
    add_geometric, analyze_buckling, assemble_geometric, assemble_stiffness, bandwidth_of,
    classify, governing, internal_forces, natural_modes, p_delta, parts_of, reactions, solve,
    solve_timed, AnalysisReport, BucklingError, BucklingMode, BucklingOptions, BucklingReport,
    BuildError, Diagnostic, DiagnosticClass, DiagnosticSeverity, ElementInstance, ElementSet,
    EnvelopePolicy, EquationMap, LoadError, LoadPlan, MemberResult, Method, ModalError, Mode,
    NodeResult, PDelta, PDeltaError, PDeltaResult, Provenance, ReportError, ResultComponent,
    ShellResult, SolveChoice, SolveFailure, SolvePart, SolveStats, Solver, StiffnessMatrix,
    TieKind, TieRows,
};
pub use element::{
    end_forces, local_axes, local_frame_stiffness, member_dofs, node_dofs, to_global, Element,
    ElementError, FrameElement, IgaPatchElement, InitialStress, ShellElement, ShellForces,
    TrussElement, DOF_NAMES, DOF_PER_NODE,
};
pub use math::{
    order, renumber, BandedMatrix, Factored, Mat3, NewIndex, OldIndex, Ordering, Permutation,
    SolveError, SparseLdlt, SparseMatrix, Vec3,
};
pub use model::{
    Area, AreaId, AreaKind, AreaLoad, BeamCoupling, BeamEnd, Combination, CombinationId,
    CouplingProblem, ElementKind, Load, LoadCase, LoadCaseId, Material, MaterialId, Member,
    MemberId, Model, ModelError, ModelIndex, NodalLoad, Node, NodeId, ObjectKind, ObjectRef,
    PatchCoupling, PatchDirection, PatchEdge, PatchId, PatchLoad, PatchTie, PatchTieId, Restraints,
    Section, SectionId, Severity, SplinePatch, Support, SupportDefinition, SupportDefinitionId,
    TieConstraint, ValidationIssue,
};
pub use spline::{BSplinePatch, BSplineSpace, PatchBasis, SplineError};
pub use tie::{mortar_rows, TieError};
