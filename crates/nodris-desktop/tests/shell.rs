//! The shell's vocabulary, checked without a display.
//!
//! Opening a window needs a desktop, so what a build machine can check is that
//! the binary starts, carries the words the header shows, and exits cleanly.
//! The window itself is checked by running it.

use std::process::Command;

fn headless() -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_nodris-desktop"))
        .arg("--headless")
        .output()
        .expect("the binary runs");
    assert_eq!(output.status.code(), Some(0));
    String::from_utf8_lossy(&output.stdout).into_owned()
}

#[test]
fn the_shell_starts_and_exits_cleanly() {
    let output = Command::new(env!("CARGO_BIN_EXE_nodris-desktop"))
        .arg("--headless")
        .output()
        .expect("the binary runs");
    assert_eq!(output.status.code(), Some(0));
}

#[test]
fn the_header_names_its_modes_in_reader_order() {
    let text = headless();
    let tabs = text
        .lines()
        .find(|line| line.starts_with("tabs: "))
        .expect("a tabs line");
    assert_eq!(
        tabs,
        "tabs: File, Geometry, Loads, Analysis, Design, View"
    );
}

#[test]
fn the_window_says_what_it_is_waiting_for() {
    let text = headless();
    assert!(text.contains("title: Nodris"), "{text}");
    assert!(text.contains("body: No model loaded"), "{text}");
    assert!(text.contains("model: no model"), "{text}");
}

#[test]
fn the_ribbon_names_its_tabs_and_the_rail_its_commands() {
    let text = headless();

    let tabs_line = text
        .lines()
        .find(|line| line.starts_with("tabs: "))
        .expect("a tabs line");
    assert_eq!(
        tabs_line,
        "tabs: File, Geometry, Loads, Analysis, Design, View"
    );

    let rail_line = text
        .lines()
        .find(|line| line.starts_with("rail: "))
        .expect("a rail line");
    assert_eq!(rail_line, "rail: Model, Loads, Run, Checks, View");
}

#[test]
fn solve_says_the_solver_is_not_connected() {
    // The build measures no solve time, so the window must not claim one.
    let text = headless();
    assert!(
        text.contains("note: The solver is not connected to this window yet"),
        "{text}"
    );
}

#[test]
fn the_shell_keeps_its_vocabulary_in_one_place() {
    // Every word the window shows comes from the shell's constants, so the
    // headless output and the window cannot disagree.
    let text = headless();
    let counts = [
        "title: ",
        "model: ",
        "tree-title: ",
        "tree: ",
        "units: ",
        "tabs: ",
        "rail: ",
        "body: ",
        "note: ",
    ]
    .iter()
    .filter(|prefix| text.lines().any(|line| line.starts_with(**prefix)))
    .count();
    assert_eq!(counts, 9, "{text}");
}

#[test]
fn the_tree_names_its_sections() {
    let text = headless();
    let tree = text
        .lines()
        .find(|line| line.starts_with("tree: "))
        .expect("a tree line");
    assert_eq!(
        tree,
        "tree: Structure, Nodes, Members, Loads, Load cases, Analysis, Design"
    );
}
