//! What the command line builds from typed text.

use nodris_app::{CommandLine, MemberKind, Point};

/// The prompt the line shows when a command waits for the end point.
const BEAM_END: &str = "Beam, end point:";

#[test]
fn the_beam_alias_builds_a_member_from_typed_points() {
    let mut line = CommandLine::new();

    assert_eq!(line.submit("L").prompt, "Beam, start point:");
    assert_eq!(line.submit("0,0,0").prompt, BEAM_END);

    let reply = line.submit("5,0,0");
    assert_eq!(reply.prompt, "Command:");
    assert!(reply.sketch_changed);
    assert_eq!(line.sketch().joints().len(), 2);
    assert_eq!(line.sketch().members().len(), 1);
    assert_eq!(line.sketch().members()[0].kind, MemberKind::Beam);
    assert_eq!(line.sketch().joints()[1].point, Point::new(5.0, 0.0, 0.0));
}

#[test]
fn the_column_alias_asks_for_a_height() {
    let mut line = CommandLine::new();

    assert_eq!(line.submit("c").prompt, "Column, base point:");
    assert_eq!(line.submit("1,2").prompt, "Column, height in m:");

    let reply = line.submit("3.5");
    assert_eq!(reply.prompt, "Command:");
    assert!(reply.sketch_changed);
    assert_eq!(line.sketch().members()[0].kind, MemberKind::Column);
    assert_eq!(line.sketch().joints()[1].point, Point::new(1.0, 2.0, 3.5));
}

#[test]
fn a_relative_point_is_measured_from_the_point_before_it() {
    let mut line = CommandLine::new();

    line.submit("BEAM");
    line.submit("@2,0,0");
    line.submit("@0,0,3");

    let joints = line.sketch().joints();
    assert_eq!(joints[0].point, Point::new(2.0, 0.0, 0.0));
    assert_eq!(joints[1].point, Point::new(2.0, 0.0, 3.0));
}

#[test]
fn an_empty_line_repeats_the_last_command() {
    let mut line = CommandLine::new();

    line.submit("L");
    line.submit("0,0,0");
    line.submit("1,0,0");

    assert_eq!(line.submit("").prompt, "Beam, start point:");
}

#[test]
fn a_bad_coordinate_keeps_the_step() {
    let mut line = CommandLine::new();

    line.submit("L");
    line.submit("0,0,0");
    let reply = line.submit("five");

    assert_eq!(reply.prompt, BEAM_END);
    assert!(reply
        .message
        .is_some_and(|message| message.contains("point")));
    assert_eq!(line.sketch().members().len(), 0);
}

#[test]
fn cancelling_leaves_the_sketch_unchanged() {
    let mut line = CommandLine::new();

    line.submit("COLUMN");
    line.submit("0,0,0");
    let reply = line.cancel();

    assert_eq!(reply.prompt, "Command:");
    assert_eq!(line.sketch().joints().len(), 0);
    assert!(!line.is_active());
}

#[test]
fn a_beam_and_a_column_make_a_frame() {
    let mut line = CommandLine::new();

    line.submit("L");
    line.submit("0,0,0");
    line.submit("4,0,0");

    line.submit("C");
    line.submit("0,0,0");
    line.submit("3");

    assert_eq!(line.sketch().joints().len(), 3);
    assert_eq!(line.sketch().members().len(), 2);
    assert_eq!(line.sketch().members()[1].kind, MemberKind::Column);
}
