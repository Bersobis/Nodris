//! The command registry and the prompt loop.
//!
//! A command owns its steps and its prompts. The shell only sends text; the
//! registry decides what the next prompt is, what a coordinate means and what
//! Enter repeats. That keeps one interaction contract instead of one state
//! machine per tool.

use crate::point::{self, Point};
use crate::sketch::{MemberKind, Sketch};

/// The prompt while no command is active.
pub const IDLE_PROMPT: &str = "Command:";

/// The one line that names what a user can type.
pub const HINT: &str = "BEAM (L) or COLUMN (C), then a point as x,y,z or @dx,dy,dz";

/// A command the registry knows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Command {
    /// A member between two points.
    Beam,
    /// A vertical member from a base point and a height.
    Column,
}

/// What a step of a command asks for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StepKind {
    /// A coordinate, typed absolute or relative.
    Point,
    /// A positive length in metres.
    Height,
}

/// One step of a command.
#[derive(Clone, Copy, Debug)]
pub struct Step {
    /// The words that follow the command name in the prompt.
    pub prompt: &'static str,
    /// What the step accepts.
    pub kind: StepKind,
}

/// A command with its name, alias and steps.
#[derive(Clone, Copy, Debug)]
pub struct CommandSpec {
    /// The command this spec describes.
    pub command: Command,
    /// The full name a user types.
    pub name: &'static str,
    /// The one-letter alias a user types.
    pub alias: &'static str,
    /// The steps, in the order the prompt asks them.
    pub steps: &'static [Step],
}

const BEAM_STEPS: [Step; 2] = [
    Step {
        prompt: "start point",
        kind: StepKind::Point,
    },
    Step {
        prompt: "end point",
        kind: StepKind::Point,
    },
];

const COLUMN_STEPS: [Step; 2] = [
    Step {
        prompt: "base point",
        kind: StepKind::Point,
    },
    Step {
        prompt: "height in m",
        kind: StepKind::Height,
    },
];

/// Every command, in the order the shell names them.
pub const COMMANDS: [CommandSpec; 2] = [
    CommandSpec {
        command: Command::Beam,
        name: "Beam",
        alias: "L",
        steps: &BEAM_STEPS,
    },
    CommandSpec {
        command: Command::Column,
        name: "Column",
        alias: "C",
        steps: &COLUMN_STEPS,
    },
];

/// The spec of a command. Every command has one.
pub fn spec(command: Command) -> &'static CommandSpec {
    match command {
        Command::Beam => &COMMANDS[0],
        Command::Column => &COMMANDS[1],
    }
}

/// The command `word` names, by full name or by alias.
pub fn lookup(word: &str) -> Option<&'static CommandSpec> {
    COMMANDS
        .iter()
        .find(|spec| spec.name.eq_ignore_ascii_case(word) || spec.alias.eq_ignore_ascii_case(word))
}

/// What the shell shows after one submission.
#[derive(Clone, Debug, PartialEq)]
pub struct Reply {
    /// The prompt for the next submission.
    pub prompt: String,
    /// What the submission did, or what was wrong with it.
    pub message: Option<String>,
    /// True when the sketch gained a member.
    pub sketch_changed: bool,
}

/// The values collected so far for the active command.
struct Active {
    command: Command,
    step: usize,
    points: Vec<Point>,
}

/// What one accepted value did to the command.
enum Next {
    /// The command wants its next step.
    Advance,
    /// Every step is complete.
    Done,
    /// The value was refused; the step stays current.
    Reject(String),
}

/// The prompt loop: typed text in, sketch geometry out.
pub struct CommandLine {
    sketch: Sketch,
    active: Option<Active>,
    last: Option<Command>,
    message: Option<String>,
}

impl CommandLine {
    /// An empty command line and an empty sketch.
    pub fn new() -> Self {
        Self {
            sketch: Sketch::new(),
            active: None,
            last: None,
            message: None,
        }
    }

    /// The sketch built so far.
    pub fn sketch(&self) -> &Sketch {
        &self.sketch
    }

    /// The last message, if a submission left one.
    pub fn message(&self) -> Option<&str> {
        self.message.as_deref()
    }

    /// True while a command waits for a value.
    pub fn is_active(&self) -> bool {
        self.active.is_some()
    }

    /// The prompt for the next submission.
    pub fn prompt(&self) -> String {
        match &self.active {
            None => IDLE_PROMPT.to_string(),
            Some(active) => {
                let spec = spec(active.command);
                format!("{}, {}:", spec.name, spec.steps[active.step].prompt)
            }
        }
    }

    /// Submit the text the user typed and accepted with Enter.
    ///
    /// An empty line at the idle prompt starts the last command again, which
    /// is the repeat a drafting tool gives on Enter.
    pub fn submit(&mut self, text: &str) -> Reply {
        let text = text.trim();
        if self.active.is_some() {
            return self.continue_command(text);
        }
        if text.is_empty() {
            return match self.last {
                Some(command) => self.start(command),
                None => self.reply(Some(format!("Type a command. {HINT}.")), false),
            };
        }
        match lookup(text) {
            Some(spec) => self.start(spec.command),
            None => self.reply(Some(format!("Unknown command `{text}`. {HINT}.")), false),
        }
    }

    /// Stop the active command.
    ///
    /// A command adds nothing until every step is complete, so a cancelled
    /// command leaves the sketch unchanged.
    pub fn cancel(&mut self) -> Reply {
        if self.active.take().is_some() {
            self.reply(Some("Command cancelled.".into()), false)
        } else {
            self.reply(None, false)
        }
    }

    /// Start `command` at its first step.
    fn start(&mut self, command: Command) -> Reply {
        self.active = Some(Active {
            command,
            step: 0,
            points: Vec::new(),
        });
        self.reply(None, false)
    }

    /// Read one line for the active command.
    fn continue_command(&mut self, text: &str) -> Reply {
        let Some(mut active) = self.active.take() else {
            return self.reply(None, false);
        };
        let kind = spec(active.command).steps[active.step].kind;
        let next = match kind {
            StepKind::Point => self.accept_point(&mut active, text),
            StepKind::Height => accept_height(&mut active, text),
        };
        match next {
            Next::Reject(message) => {
                self.active = Some(active);
                self.reply(Some(message), false)
            }
            Next::Advance => {
                self.active = Some(active);
                self.reply(None, false)
            }
            Next::Done => self.finish(active),
        }
    }

    /// Read a point for the active command, relative to the point before it.
    fn accept_point(&self, active: &mut Active, text: &str) -> Next {
        let base = active
            .points
            .last()
            .copied()
            .or_else(|| self.sketch.last_point())
            .unwrap_or(Point::ORIGIN);
        match point::parse(text, base) {
            Err(error) => Next::Reject(error.to_string()),
            Ok(point) => {
                if active.points.last().is_some_and(|last| last.same_as(point)) {
                    return Next::Reject(
                        "That point repeats the one before it. Enter a different point.".into(),
                    );
                }
                active.points.push(point);
                active.step += 1;
                if active.step == spec(active.command).steps.len() {
                    Next::Done
                } else {
                    Next::Advance
                }
            }
        }
    }

    /// Build the geometry the completed command describes.
    fn finish(&mut self, active: Active) -> Reply {
        let command = active.command;
        let (start, end) = (active.points[0], active.points[1]);
        if start.same_as(end) {
            return self.reply(
                Some("A member needs two points at different positions.".into()),
                false,
            );
        }

        let member_kind = match command {
            Command::Beam => MemberKind::Beam,
            Command::Column => MemberKind::Column,
        };
        let start = self.joint_for(start);
        let end = self.joint_for(end);
        if let Err(error) = self.sketch.add_member(start, end, member_kind) {
            return self.reply(Some(error.to_string()), false);
        }

        self.last = Some(command);
        let message = summary(spec(command).name, &self.sketch);
        self.reply(Some(message), true)
    }

    /// The joint at `point`, reusing an existing joint instead of stacking a
    /// second one at the same position.
    fn joint_for(&mut self, point: Point) -> crate::sketch::JointId {
        self.sketch
            .joint_at(point)
            .unwrap_or_else(|| self.sketch.add_joint(point))
    }

    /// Store the message and build the reply for the current state.
    fn reply(&mut self, message: Option<String>, sketch_changed: bool) -> Reply {
        let prompt = self.prompt();
        self.message = message;
        Reply {
            prompt,
            message: self.message.clone(),
            sketch_changed,
        }
    }
}

impl Default for CommandLine {
    fn default() -> Self {
        Self::new()
    }
}

/// Read a height for the active command and turn it into the top point.
fn accept_height(active: &mut Active, text: &str) -> Next {
    let Ok(height) = text.parse::<f64>() else {
        return Next::Reject("Enter the height as a number of metres, for example 3.0.".into());
    };
    if !height.is_finite() || height <= 0.0 {
        return Next::Reject("The height must be a positive number of metres.".into());
    }

    let base = active.points.last().copied().unwrap_or(Point::ORIGIN);
    let top = Point::new(base.x, base.y, base.z + height);
    active.points.push(top);
    active.step += 1;
    if active.step == spec(active.command).steps.len() {
        Next::Done
    } else {
        Next::Advance
    }
}

/// What a completed command reports: the counts it left in the sketch.
fn summary(name: &str, sketch: &Sketch) -> String {
    format!(
        "{name} added. The sketch has {} and {}.",
        count(sketch.joints().len(), "joint"),
        count(sketch.members().len(), "member")
    )
}

/// A count with its noun, singular when the count is one.
fn count(number: usize, noun: &str) -> String {
    if number == 1 {
        format!("{number} {noun}")
    } else {
        format!("{number} {noun}s")
    }
}
