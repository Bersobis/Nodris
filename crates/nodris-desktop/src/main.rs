//! The desktop shell.
//!
//! The layout follows Tekla Structural Designer, SCIA Engineer and AxisVM.
//! The window is a consumer of the kernel: this file holds the words and rows
//! the shell shows, the open state of the model browser, and the one action it
//! can start, Run analysis. The solver is not linked to this build yet, so Run
//! analysis says so in the status bar instead of printing a time it did not
//! measure.
//!
//! The command line is the other entry point: it sends typed text to the
//! application crate, which owns the steps and prompts of a command. The
//! window keeps no state machine of its own.
//!
//! `--headless` prints the shell vocabulary and exits without opening a window,
//! which is what a build machine or a test can check.

slint::include_modules!();

use std::cell::RefCell;
use std::rc::Rc;

use nodris_app::{CommandLine, HINT};

/// The ribbon tabs, in the order a reader expects: file, modelling, loads,
/// analysis, design, view.
const TABS: [&str; 6] = ["File", "Geometry", "Loads", "Analysis", "Design", "View"];

/// What the window calls itself.
const TITLE: &str = "Nodris";

/// What the menu bar and view toolbar show while no model is open.
const MODEL: &str = "no model";

/// The heading of the tree dock.
const TREE_TITLE: &str = "Model content";

/// The units the status bar names while no model is open.
const UNITS: &str = "kN, m";

/// What the empty viewport says.
const EMPTY: &str = "No model loaded";

/// What Solve reports until the solver is wired into the window.
const NOTE: &str = "The solver is not connected to this window yet";

/// A section of the model browser and the rows under it. A section with a
/// child row is expandable; the window asks Rust to open or close it, so the
/// chevron is a control and not a mark.
struct Section {
    name: &'static str,
    children: &'static [&'static str],
}

const SECTIONS: [Section; 4] = [
    Section {
        name: "Structure",
        children: &["Nodes", "Members"],
    },
    Section {
        name: "Loads",
        children: &["Load cases"],
    },
    Section {
        name: "Analysis",
        children: &[],
    },
    Section {
        name: "Design",
        children: &[],
    },
];

/// One row of the browser as the window draws it.
struct Row {
    label: &'static str,
    depth: i32,
    expandable: bool,
    open: bool,
}

/// The demo load cases. They name kinds of load, not measured values.
const CASES: [(&str, &str); 4] = [
    ("Dead load", "Permanent"),
    ("Live load", "Variable"),
    ("Wind +X", "Variable"),
    ("Seismic", "Accidental"),
];

/// The demo load combinations.
const COMBINATIONS: [(&str, &str, &str); 3] = [
    ("C1", "Dead and live", "Ultimate"),
    ("C2", "Dead and wind +X", "Ultimate"),
    ("C3", "Dead and live", "Service"),
];

/// The result lines the dock lists. The solver is not linked, so every value
/// stays a dash.
const RESULTS: [(&str, &str); 5] = [
    ("Axial force N", "kN"),
    ("Shear force V", "kN"),
    ("Bending moment M", "kN·m"),
    ("Deflection u", "mm"),
    ("Stress, von Mises", "MPa"),
];

/// The rows of the browser, given which sections are open.
fn rows(open: &[bool]) -> Vec<Row> {
    let mut rows = Vec::new();
    for (index, section) in SECTIONS.iter().enumerate() {
        let is_open = open.get(index).copied().unwrap_or(true);
        rows.push(Row {
            label: section.name,
            depth: 0,
            expandable: !section.children.is_empty(),
            open: is_open,
        });
        if is_open {
            for child in section.children {
                rows.push(Row {
                    label: child,
                    depth: 1,
                    expandable: false,
                    open: false,
                });
            }
        }
    }
    rows
}

/// The section a browser row belongs to, so an expander click finds its owner.
fn section_at(row_index: usize, open: &[bool]) -> Option<usize> {
    let mut at = 0usize;
    for (section, is_open) in open.iter().enumerate() {
        if at == row_index {
            return Some(section);
        }
        at += 1;
        if *is_open {
            at += SECTIONS[section].children.len();
        }
    }
    None
}

/// A Slint model from a list of names.
fn strings(items: &[&str]) -> slint::ModelRc<slint::SharedString> {
    let values: Vec<slint::SharedString> = items.iter().map(|item| (*item).into()).collect();
    slint::ModelRc::from(values.as_slice())
}

/// Send the browser rows the window draws, with the chevron state of each.
fn show_tree(window: &AppWindow, open: &[bool]) {
    let rows = rows(open);
    let labels: Vec<&str> = rows.iter().map(|row| row.label).collect();
    let depths: Vec<i32> = rows.iter().map(|row| row.depth).collect();
    let expandable: Vec<bool> = rows.iter().map(|row| row.expandable).collect();
    let is_open: Vec<bool> = rows.iter().map(|row| row.open).collect();

    window.set_tree_labels(strings(&labels));
    window.set_tree_depths(slint::ModelRc::from(depths.as_slice()));
    window.set_tree_expandable(slint::ModelRc::from(expandable.as_slice()));
    window.set_tree_open(slint::ModelRc::from(is_open.as_slice()));
}

fn main() -> Result<(), slint::PlatformError> {
    if std::env::args().any(|argument| argument == "--headless") {
        // The shell's vocabulary, without a display.
        let tree: Vec<&str> = rows(&[true; 4]).iter().map(|row| row.label).collect();
        println!("title: {TITLE}");
        println!("model: {MODEL}");
        println!("tree-title: {TREE_TITLE}");
        println!("tree: {}", tree.join(", "));
        println!("units: {UNITS}");
        println!("tabs: {}", TABS.join(", "));
        println!("body: {EMPTY}");
        println!("note: {NOTE}");
        println!("command: {}", CommandLine::new().prompt());
        println!("command-hint: {HINT}");
        return Ok(());
    }

    let window = AppWindow::new()?;
    window.set_title_text(TITLE.into());
    window.set_model_name(MODEL.into());
    window.set_tree_title(TREE_TITLE.into());
    window.set_units_text(UNITS.into());
    window.set_empty_text(EMPTY.into());
    window.set_tabs(strings(&TABS));

    // The command line keeps the steps; the window only sends the text and
    // shows the prompt and the result it gets back.
    let command_line = Rc::new(RefCell::new(CommandLine::new()));
    window.set_command_prompt(command_line.borrow().prompt().into());
    window.set_command_hint(HINT.into());

    // The browser rows and their open state; Rust owns both.
    let open_state = Rc::new(RefCell::new([true; SECTIONS.len()]));
    show_tree(&window, open_state.borrow().as_slice());

    // The docked tables, from the same list the browser names.
    let cases: Vec<LoadCase> = CASES
        .iter()
        .enumerate()
        .map(|(index, (label, kind))| LoadCase {
            number: index as i32 + 1,
            label: (*label).into(),
            kind: (*kind).into(),
        })
        .collect();
    let combinations: Vec<Combination> = COMBINATIONS
        .iter()
        .map(|(id, label, kind)| Combination {
            id: (*id).into(),
            label: (*label).into(),
            kind: (*kind).into(),
        })
        .collect();
    let results: Vec<ResultLine> = RESULTS
        .iter()
        .map(|(label, unit)| ResultLine {
            label: (*label).into(),
            value: "—".into(),
            unit: (*unit).into(),
        })
        .collect();
    window.set_load_cases(slint::ModelRc::from(cases.as_slice()));
    window.set_combinations(slint::ModelRc::from(combinations.as_slice()));
    window.set_results(slint::ModelRc::from(results.as_slice()));

    let handle = window.as_weak();
    let line = command_line.clone();
    window.on_command_submitted(move |text| {
        if let Some(window) = handle.upgrade() {
            let reply = line.borrow_mut().submit(text.as_str());
            window.set_command_prompt(reply.prompt.into());
            window.set_command_message(reply.message.unwrap_or_default().into());
        }
    });

    let handle = window.as_weak();
    let line = command_line.clone();
    window.on_command_cancelled(move || {
        if let Some(window) = handle.upgrade() {
            let reply = line.borrow_mut().cancel();
            window.set_command_prompt(reply.prompt.into());
            window.set_command_message(reply.message.unwrap_or_default().into());
        }
    });

    // Run analysis has nothing to call yet, so it reports that once and keeps
    // the status bar honest.
    let handle = window.as_weak();
    window.on_run_solve(move || {
        if let Some(window) = handle.upgrade() {
            window.set_note_text(NOTE.into());
        }
    });

    // A one-shot command leaves the shell here. No file backend is linked yet,
    // so the status bar says which command arrived and that it stopped.
    let handle = window.as_weak();
    window.on_command_triggered(move |command| {
        if let Some(window) = handle.upgrade() {
            let note = format!("{command} has no handler in this window yet");
            window.set_note_text(note.into());
        }
    });

    // A tool mode is state. The shell already shows it; Rust keeps it too, so
    // a later model edit knows which tool is armed.
    let handle = window.as_weak();
    window.on_tool_selected(move |tool| {
        if let Some(window) = handle.upgrade() {
            window.set_active_tool(tool);
        }
    });

    // Selections leave the shell so the application, not the view, holds them.
    let handle = window.as_weak();
    window.on_tree_selected_changed(move |index| {
        if let Some(window) = handle.upgrade() {
            window.set_tree_selected(index);
        }
    });

    let handle = window.as_weak();
    window.on_case_selected(move |index| {
        if let Some(window) = handle.upgrade() {
            window.set_active_case(index);
        }
    });

    // Open or close a section of the browser.
    let handle = window.as_weak();
    window.on_tree_expand_toggled({
        let open_state = open_state.clone();
        move |row| {
            if let Some(window) = handle.upgrade() {
                let mut open = open_state.borrow_mut();
                if let Some(section) = section_at(row.max(0) as usize, open.as_slice()) {
                    open[section] = !open[section];
                    show_tree(&window, open.as_slice());
                }
            }
        }
    });

    window.run()
}
