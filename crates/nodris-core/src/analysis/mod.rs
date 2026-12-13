//! Assembly: the element set, the equation numbering and the stiffness matrix.
//!
//! [`ElementSet`] is the one place that turns a model into elements, and
//! [`EquationMap`] is the one place that turns a global degree of freedom into
//! an equation number. Loads, reactions and ties all read the same map, so a
//! restraint removed in one step cannot be reintroduced by another.
//!
//! [`ElementSet::apply_supports`] narrows that map: restrained degrees of
//! freedom, tied ones and free ones with a zero diagonal stop being unknowns.
//! [`TieRows`] is the table behind a tie, and [`ElementSet::expansion`] is what
//! sends a tied degree of freedom's stiffness to its masters.
//! [`assemble_stiffness`] then adds the elements into one banded matrix,
//! allocated at the bandwidth the connectivity implies, and [`solve`] answers
//! the reduced system. [`reactions`] reads the same elements backwards to find
//! what each support carried.
//!
//! [`LoadPlan`] expands one combination into the loads an analysis applies and
//! turns them into the right-hand side over the same numbering, keeping the
//! applied nodal loads separate from the equivalent ones so reaction recovery
//! subtracts each exactly once.

mod assemble;
mod buckling;
mod diagnostic;
mod envelope;
mod loads;
mod modal;
mod p_delta;
mod parts;
mod provenance;
mod report;

pub use assemble::{
    add_geometric, assemble_geometric, assemble_stiffness, bandwidth_of, internal_forces,
    reactions, solve, solve_timed, BuildError, ElementInstance, ElementSet, EquationMap,
    SolveChoice, SolveFailure, SolveStats, Solver, StiffnessMatrix, TieKind, TieRows,
};
pub use buckling::{
    analyze_buckling, BucklingError, BucklingMode, BucklingOptions, BucklingReport,
};
pub use diagnostic::{classify, Diagnostic, DiagnosticClass, DiagnosticSeverity};
pub use envelope::{governing, EnvelopePolicy, ResultComponent};
pub use loads::{LoadError, LoadPlan};
pub use modal::{natural_modes, ModalError, Mode};
pub use p_delta::{p_delta, PDelta, PDeltaError, PDeltaResult};
pub use parts::{parts_of, SolvePart};
pub use provenance::{Method, Provenance};
pub use report::{AnalysisReport, MemberResult, NodeResult, ReportError, ShellResult};
