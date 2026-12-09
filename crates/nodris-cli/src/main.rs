//! Command line entry point.
//!
//! One command so far: `modeling`, which reads a document, reports what its
//! generator cannot produce, and can write a snapshot with the modeling block
//! removed. The snapshot is deliberately one way — a review copy that cannot
//! silently re-expand later.

use std::process::ExitCode;

use nodris_core::model::{ObjectRef, Severity};
use nodris_core::modeling::{is_blocking, validate_issues};
use nodris_io::{read_model_document, write_model_document, ImportMode};

/// Exit code for a document that cannot be expanded.
const BLOCKING: u8 = 1;
/// Exit code for a command that could not run at all.
const FAILED: u8 = 2;

fn main() -> ExitCode {
    let mut arguments = std::env::args().skip(1);
    match arguments.next().as_deref() {
        Some("modeling") => ExitCode::from(modeling(arguments.collect())),
        Some("--help" | "-h") | None => {
            println!("{USAGE}");
            ExitCode::SUCCESS
        }
        Some(other) => {
            eprintln!("unknown command `{other}`\n\n{USAGE}");
            ExitCode::from(FAILED)
        }
    }
}

const USAGE: &str = "nodris modeling <file> [--check] [--out FILE] [--json]

  --check       report what the generator cannot produce, exit 1 if anything blocks
  --out FILE    write a snapshot with the modeling block removed
  --json        print the issues as JSON";

/// `modeling <file> [--check] [--out FILE] [--json]`.
fn modeling(arguments: Vec<String>) -> u8 {
    let mut file: Option<String> = None;
    let mut check = false;
    let mut json = false;
    let mut out: Option<String> = None;

    let mut remaining = arguments.into_iter();
    while let Some(argument) = remaining.next() {
        match argument.as_str() {
            "--check" => check = true,
            "--json" => json = true,
            "--out" => match remaining.next() {
                Some(path) => out = Some(path),
                None => {
                    eprintln!("--out needs a file name");
                    return FAILED;
                }
            },
            other if other.starts_with("--") => {
                eprintln!("unknown option `{other}`");
                return FAILED;
            }
            other => file = Some(other.to_string()),
        }
    }

    let Some(path) = file else {
        eprintln!("modeling needs a document\n\n{USAGE}");
        return FAILED;
    };

    let text = match std::fs::read_to_string(&path) {
        Ok(text) => text,
        Err(error) => {
            eprintln!("{path}: {error}");
            return FAILED;
        }
    };
    let mut document = match read_model_document(&text, ImportMode::Strict) {
        Ok(read) => read.document,
        Err(error) => {
            eprintln!("{path}: {error}");
            return FAILED;
        }
    };

    let Some(modeling) = document.modeling.clone() else {
        eprintln!("{path}: no modeling section");
        return FAILED;
    };
    let issues = validate_issues(&modeling, &document.model);

    if json {
        println!("{}", render_json(&issues));
    } else if check {
        for issue in &issues {
            println!(
                "{}",
                render_line(issue.severity, issue.object, &issue.message)
            );
        }
    }

    if let Some(out) = out {
        // A snapshot keeps the model and drops the rules: re-reading it gives a
        // v1 document with no generator to re-run.
        document.modeling = None;
        match write_model_document(&document) {
            Ok(text) => {
                if let Err(error) = std::fs::write(&out, text) {
                    eprintln!("{out}: {error}");
                    return FAILED;
                }
            }
            Err(error) => {
                eprintln!("{out}: {error}");
                return FAILED;
            }
        }
    }

    if check && is_blocking(&issues) {
        return BLOCKING;
    }
    0
}

/// One issue, in the form a terminal or a log line prints.
fn render_line(severity: Severity, object: ObjectRef, message: &str) -> String {
    let object = match object.id {
        Some(id) => format!("{} {id}: ", object.kind.as_str()),
        None => String::new(),
    };
    format!("{}: {object}{message}", severity.as_str())
}

/// The issues as a JSON array, without pulling a serialiser into the binary for
/// four fields.
fn render_json(issues: &[nodris_core::model::ValidationIssue]) -> String {
    let items: Vec<String> = issues
        .iter()
        .map(|issue| {
            let object = match issue.object.id {
                Some(id) => format!("\"{} {id}\"", issue.object.kind.as_str()),
                None => format!("\"{}\"", issue.object.kind.as_str()),
            };
            format!(
                "{{\"severity\":\"{}\",\"object\":{object},\"message\":\"{}\"}}",
                issue.severity.as_str(),
                escape(&issue.message)
            )
        })
        .collect();
    format!("[{}]", items.join(","))
}

/// Escapes the two characters that can break a JSON string here.
fn escape(text: &str) -> String {
    text.replace('\\', "\\\\").replace('"', "\\\"")
}
