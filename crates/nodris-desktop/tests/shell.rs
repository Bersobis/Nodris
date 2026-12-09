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
