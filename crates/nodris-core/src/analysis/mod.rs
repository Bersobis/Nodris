//! Assembly: the element set, the equation numbering and the stiffness matrix.
//!
//! [`ElementSet`] is the one place that turns a model into elements, and
//! [`EquationMap`] is the one place that turns a global degree of freedom into
//! an equation number. Loads, reactions and ties all read the same map, so a
//! restraint removed in one step cannot be reintroduced by another.
//!
//! [`assemble_stiffness`] adds the elements into one banded matrix, allocated
//! at the bandwidth the connectivity implies so the band never grows while it
//! fills. Restraints, zero diagonals and the right-hand side arrive in the
//! steps after this one.

mod assemble;

pub use assemble::{
    assemble_stiffness, bandwidth_of, BuildError, ElementInstance, ElementSet, EquationMap,
    StiffnessMatrix,
};
