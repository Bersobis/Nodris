//! Assembly: the element set, the equation numbering and the stiffness matrix.
//!
//! [`ElementSet`] is the one place that turns a model into elements, and
//! [`EquationMap`] is the one place that turns a global degree of freedom into
//! an equation number. Loads, reactions and ties all read the same map, so a
//! restraint removed in one step cannot be reintroduced by another.
//!
//! The assembled system and the solver arrive in the steps after this one; this
//! module currently stops at the numbering.

mod assemble;

pub use assemble::{BuildError, ElementInstance, ElementSet, EquationMap};
