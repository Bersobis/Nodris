//! The shell's vocabulary, checked without a display.
//!
//! Opening a window needs a desktop, so what a build machine can check is that
//! the binary starts, carries the menu the plan names, and exits cleanly. The
//! window itself is verified by running it.

use std::process::Command;

fn shell() -> Command {
    Command::new(env!("CARGO_BIN_EXE_nodris-desktop"))
}

#[test]
fn the_shell_starts_and_exits_cleanly() {
    let output = shell().arg("--headless").output().expect("the binary runs");
    assert_eq!(output.status.code(), Some(0));
}

#[test]
fn the_menu_is_the_one_the_plan_names() {
    let output = shell().arg("--headless").output().expect("the binary runs");
    let text = String::from_utf8_lossy(&output.stdout);
    for item in ["File", "Edit", "View", "Options", "Standards", "Help"] {
        assert!(text.contains(item), "{item} missing from {text}");
    }
    // And in the order a reader expects.
    let file = text.find("File").expect("File");
    let help = text.find("Help").expect("Help");
    assert!(file < help, "{text}");
}

#[test]
fn the_window_has_a_title_and_says_what_it_is_waiting_for() {
    let output = shell().arg("--headless").output().expect("the binary runs");
    let text = String::from_utf8_lossy(&output.stdout);
    assert!(text.contains("title: Nodris"), "{text}");
    assert!(text.contains("No model loaded"), "{text}");
}

#[test]
fn the_ribbon_names_its_tabs_and_the_rail_its_commands() {
    let output = shell().arg("--headless").output().expect("the binary runs");
    let text = String::from_utf8_lossy(&output.stdout);

    for tab in ["File", "Geometry", "Loads", "Analysis", "Design", "View"] {
        assert!(text.contains(tab), "{tab} missing from {text}");
    }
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
fn the_shell_keeps_its_vocabulary_in_one_place() {
    // Every word the window shows comes from the shell's constants, so the
    // headless output and the window cannot disagree.
    let output = shell().arg("--headless").output().expect("the binary runs");
    let text = String::from_utf8_lossy(&output.stdout);
    let counts = ["title: ", "menu: ", "tabs: ", "rail: ", "body: "]
        .iter()
        .filter(|prefix| text.lines().any(|line| line.starts_with(**prefix)))
        .count();
    assert_eq!(counts, 5, "{text}");
}
