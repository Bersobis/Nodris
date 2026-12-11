//! The application layer between the desktop window and the model.
//!
//! The command line owns the steps, prompts and repeat behaviour of a
//! multi-step command. The window reports typed text and picked points; it
//! does not keep a state machine of its own.
//!
//! Nothing here depends on a UI toolkit, so the same command line can run in a
//! test, in the headless shell or under the window.

pub mod command;
pub mod point;
pub mod sketch;

pub use command::{lookup, Command, CommandLine, CommandSpec, Reply, HINT, IDLE_PROMPT};
pub use point::{parse as parse_point, Point, PointError};
pub use sketch::{Joint, JointId, Member, MemberId, MemberKind, Sketch, SketchError};
