//! The desktop shell.
//!
//! The window is a consumer of the kernel: this file holds the words the shell
//! shows and the one action it can start, Solve. The solver is not linked to
//! this build yet, so Solve says so in the viewport instead of printing a time
//! it did not measure.
//!
//! `--headless` prints the shell vocabulary and exits without opening a window,
//! which is what a build machine or a test can check.

slint::include_modules!();

/// The mode pills in the header, in the order a reader expects.
const TABS: [&str; 6] = ["File", "Geometry", "Loads", "Analysis", "Design", "View"];

/// The left rail, one command per entry.
const RAIL: [&str; 5] = ["Model", "Loads", "Run", "Checks", "View"];

/// What the window calls itself.
const TITLE: &str = "Nodris";

/// What the model stepper shows while no model is open.
const MODEL: &str = "no model";

/// The model tree: section rows are always named; child rows are dimmed while
/// no model is open, because the list behind them is empty.
const TREE: [(&str, i32); 7] = [
    ("Structure", 0),
    ("Nodes", 1),
    ("Members", 1),
    ("Loads", 0),
    ("Load cases", 1),
    ("Analysis", 0),
    ("Design", 0),
];

/// The heading of the tree dock.
const TREE_TITLE: &str = "Model content";

/// The units the status bar names while no model is open.
const UNITS: &str = "kN, m";

/// What the empty viewport says.
const EMPTY: &str = "No model loaded";

/// What Solve reports until the solver is wired into the window.
const NOTE: &str = "The solver is not connected to this window yet";

/// A Slint model from a list of names.
fn strings(items: &[&str]) -> slint::ModelRc<slint::SharedString> {
    let values: Vec<slint::SharedString> = items.iter().map(|item| (*item).into()).collect();
    slint::ModelRc::from(values.as_slice())
}

fn main() -> Result<(), slint::PlatformError> {
    if std::env::args().any(|argument| argument == "--headless") {
        // The shell's vocabulary, without a display.
        println!("title: {TITLE}");
        println!("model: {MODEL}");
        println!("tree-title: {TREE_TITLE}");
        println!(
            "tree: {}",
            TREE.iter().map(|(label, _)| *label).collect::<Vec<_>>().join(", ")
        );
        println!("units: {UNITS}");
        println!("tabs: {}", TABS.join(", "));
        println!("rail: {}", RAIL.join(", "));
        println!("body: {EMPTY}");
        println!("note: {NOTE}");
        return Ok(());
    }

    let window = AppWindow::new()?;
    window.set_title_text(TITLE.into());
    window.set_model_name(MODEL.into());
    window.set_tree_title(TREE_TITLE.into());
    window.set_units_text(UNITS.into());
    window.set_tree_labels(strings(&TREE.iter().map(|(label, _)| *label).collect::<Vec<_>>()));
    window.set_tree_depths(slint::ModelRc::from(
        TREE.iter().map(|(_, depth)| *depth).collect::<Vec<i32>>().as_slice(),
    ));
    window.set_empty_text(EMPTY.into());
    window.set_tabs(strings(&TABS));
    window.set_rail(strings(&RAIL));

    // Solve has nothing to call yet, so it reports that once and keeps the
    // viewport honest.
    let handle = window.as_weak();
    window.on_run_solve(move || {
        if let Some(window) = handle.upgrade() {
            window.set_note_text(NOTE.into());
        }
    });

    window.run()
}
