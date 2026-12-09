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

/// What the window calls itself.
const TITLE: &str = "Nodris";

/// What the empty viewport says.
const EMPTY: &str = "No model loaded";

fn main() -> Result<(), slint::PlatformError> {
    if std::env::args().any(|argument| argument == "--headless") {
        // The shell's vocabulary, without a display.
        println!("title: {TITLE}");
        println!("menu: {}", MENU.join(", "));
        println!("body: {EMPTY}");
        return Ok(());
    }

    let window = AppWindow::new()?;
    window.set_title_text(TITLE.into());
    window.set_empty_text(EMPTY.into());
    let menu: Vec<slint::SharedString> = MENU.iter().map(|item| (*item).into()).collect();
    window.set_menu(slint::ModelRc::from(menu.as_slice()));
    window.run()
}
