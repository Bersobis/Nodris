//! The desktop shell.
//!
//! The window is a consumer of the kernel: it holds the vocabulary, hands it to
//! Slint, and keeps decisions out of event handlers. This step is the shell
//! alone — a window, a menu bar and a body that says what it is waiting for.
//!
//! `--headless` prints the shell's vocabulary and exits without opening a
//! window, which is what a build machine or a test can check. Opening the
//! window itself needs a display.

slint::include_modules!();

/// The menu bar, in the order a reader expects it.
const MENU: [&str; 6] = ["File", "Edit", "View", "Options", "Standards", "Help"];

/// The ribbon tabs. Empty tabs are named but carry no commands yet.
const TABS: [&str; 6] = ["File", "Geometry", "Loads", "Analysis", "Design", "View"];

/// The left rail, one command per entry.
const RAIL: [&str; 5] = ["Model", "Loads", "Run", "Checks", "View"];

/// What the window calls itself.
const TITLE: &str = "Nodris";

/// What the empty viewport says.
const EMPTY: &str = "No model loaded";

/// A Slint model from a list of names.
fn strings(items: &[&str]) -> slint::ModelRc<slint::SharedString> {
    let values: Vec<slint::SharedString> = items.iter().map(|item| (*item).into()).collect();
    slint::ModelRc::from(values.as_slice())
}

fn main() -> Result<(), slint::PlatformError> {
    if std::env::args().any(|argument| argument == "--headless") {
        // The shell's vocabulary, without a display.
        println!("title: {TITLE}");
        println!("menu: {}", MENU.join(", "));
        println!("tabs: {}", TABS.join(", "));
        println!("rail: {}", RAIL.join(", "));
        println!("body: {EMPTY}");
        return Ok(());
    }

    let window = AppWindow::new()?;
    window.set_title_text(TITLE.into());
    window.set_empty_text(EMPTY.into());
    window.set_menu(strings(&MENU));
    window.set_tabs(strings(&TABS));
    window.set_rail(strings(&RAIL));
    window.run()
}
