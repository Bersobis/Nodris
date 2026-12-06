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

mod assemble;

pub use assemble::{
    assemble_stiffness, bandwidth_of, internal_forces, reactions, solve, BuildError,
    ElementInstance, ElementSet, EquationMap, SolveFailure, StiffnessMatrix, TieKind, TieRows,
};
