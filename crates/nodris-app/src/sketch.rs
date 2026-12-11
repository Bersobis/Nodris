//! The sketch the command line builds: joints and the members between them.

use std::fmt;

use crate::point::Point;

/// The stable id of a joint in the sketch.
pub type JointId = u32;

/// The stable id of a member in the sketch.
pub type MemberId = u32;

/// One joint at a position.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Joint {
    /// The joint id, unique in the sketch.
    pub id: JointId,
    /// The joint position in metres.
    pub point: Point,
}

/// What kind of member joins two joints.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MemberKind {
    /// A member between two points chosen by the user.
    Beam,
    /// A vertical member made from a base point and a height.
    Column,
}

impl MemberKind {
    /// The word the interface uses for this kind.
    pub fn word(self) -> &'static str {
        match self {
            MemberKind::Beam => "beam",
            MemberKind::Column => "column",
        }
    }
}

/// One member between two joints.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Member {
    /// The member id, unique in the sketch.
    pub id: MemberId,
    /// The joint at the start.
    pub start: JointId,
    /// The joint at the end.
    pub end: JointId,
    /// The kind of member.
    pub kind: MemberKind,
}

/// Why a member could not join two joints.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SketchError {
    /// A joint id is not in the sketch.
    UnknownJoint(JointId),
    /// The two joints sit at the same position.
    ZeroLength,
}

impl fmt::Display for SketchError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SketchError::UnknownJoint(id) => {
                write!(formatter, "Joint {id} is not in the sketch.")
            }
            SketchError::ZeroLength => {
                formatter.write_str("A member needs two joints at different positions.")
            }
        }
    }
}

/// The joints and members built by the commands.
///
/// Ids start at one and never change, so a later selection or undo step can
/// name an object without knowing its row.
#[derive(Clone, Debug)]
pub struct Sketch {
    joints: Vec<Joint>,
    members: Vec<Member>,
    next_joint: JointId,
    next_member: MemberId,
}

impl Sketch {
    /// An empty sketch.
    pub fn new() -> Self {
        Self {
            joints: Vec::new(),
            members: Vec::new(),
            next_joint: 1,
            next_member: 1,
        }
    }

    /// The joints, in the order they were added.
    pub fn joints(&self) -> &[Joint] {
        &self.joints
    }

    /// The members, in the order they were added.
    pub fn members(&self) -> &[Member] {
        &self.members
    }

    /// The joint with `id`, if it exists.
    pub fn joint(&self, id: JointId) -> Option<&Joint> {
        self.joints.iter().find(|joint| joint.id == id)
    }

    /// The id of an existing joint at `point`, if the sketch has one.
    pub fn joint_at(&self, point: Point) -> Option<JointId> {
        self.joints
            .iter()
            .find(|joint| joint.point.same_as(point))
            .map(|joint| joint.id)
    }

    /// The position of the most recent joint, which a relative coordinate
    /// measures from when the current command has no point yet.
    pub fn last_point(&self) -> Option<Point> {
        self.joints.last().map(|joint| joint.point)
    }

    /// Add a joint and return its id.
    pub fn add_joint(&mut self, point: Point) -> JointId {
        let id = self.next_joint;
        self.next_joint += 1;
        self.joints.push(Joint { id, point });
        id
    }

    /// Join two existing joints, refusing a zero-length member.
    pub fn add_member(
        &mut self,
        start: JointId,
        end: JointId,
        kind: MemberKind,
    ) -> Result<MemberId, SketchError> {
        let start_joint = self.joint(start).ok_or(SketchError::UnknownJoint(start))?;
        let end_joint = self.joint(end).ok_or(SketchError::UnknownJoint(end))?;
        if start_joint.point.same_as(end_joint.point) {
            return Err(SketchError::ZeroLength);
        }

        let id = self.next_member;
        self.next_member += 1;
        self.members.push(Member {
            id,
            start,
            end,
            kind,
        });
        Ok(id)
    }

    /// True when the sketch has no joints and no members.
    pub fn is_empty(&self) -> bool {
        self.joints.is_empty() && self.members.is_empty()
    }
}

impl Default for Sketch {
    fn default() -> Self {
        Self::new()
    }
}
