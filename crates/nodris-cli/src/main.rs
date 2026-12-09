//! Command line entry point.
//!
//! One command so far: `modeling`, which reads a document, reports what its
//! generator cannot produce, and can write a snapshot with the modeling block
//! removed. The snapshot is deliberately one way — a review copy that cannot
//! silently re-expand later.

use std::process::ExitCode;

use nodris_core::analysis::{analyze_buckling, BucklingOptions};
use nodris_core::design::{buckling_factor, DesignBasis, DesignReport};
use nodris_core::model::{CombinationId, ObjectRef, Severity};
use nodris_core::modeling::{is_blocking, validate_issues};
use nodris_io::compare::compare;
use nodris_io::csv as tables;
use nodris_io::fingerprint::model_fingerprint;
use nodris_io::{migrate_model_text, read_model_document, write_model_document, ImportMode};

/// Exit code for a document that cannot be expanded.
const BLOCKING: u8 = 1;
/// Exit code for a command that could not run at all.
const FAILED: u8 = 2;

fn main() -> ExitCode {
    let mut arguments = std::env::args().skip(1);
    match arguments.next().as_deref() {
        Some("modeling") => ExitCode::from(modeling(arguments.collect())),
        Some("design-check") => ExitCode::from(design_check(arguments.collect())),
        Some("migrate") => ExitCode::from(migrate(arguments.collect())),
        Some("fingerprint") => ExitCode::from(fingerprint(arguments.collect())),
        Some("diff") => ExitCode::from(diff(arguments.collect())),
        Some("export-csv") => ExitCode::from(export_csv(arguments.collect())),
        Some("import-csv") => ExitCode::from(import_csv(arguments.collect())),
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
       design-check <file> --combination ID

  modeling
    --check       report what the generator cannot produce, exit 1 if anything blocks
    --out FILE    write a snapshot with the modeling block removed
    --json        print the issues as JSON

  design-check
    reports the buckling factor as an indicative value, never as a code check

  migrate <file> --out FILE
    rewrites a legacy document as v1; never writes over its input

  fingerprint <file>
    prints the model's fingerprint, sixteen hex digits

  diff <left> <right>
    lists the objects that were added, removed or changed, one per line

  export-csv <model.json> --out FILE
  import-csv <tables.csv> --out FILE
    the model tables, with a documented column contract";

/// `export-csv <model.json> --out FILE`.
fn export_csv(arguments: Vec<String>) -> u8 {
    let Some((file, out)) = two_paths(arguments, "export-csv") else {
        return FAILED;
    };
    let model = match read_model(&file) {
        Ok(model) => model,
        Err(code) => return code,
    };
    match std::fs::write(&out, tables::export(&model)) {
        Ok(()) => {
            println!("{out}: {} tables", tables::TABLES.len());
            0
        }
        Err(error) => {
            eprintln!("{out}: {error}");
            FAILED
        }
    }
}

/// `import-csv <tables.csv> --out FILE`.
fn import_csv(arguments: Vec<String>) -> u8 {
    let Some((file, out)) = two_paths(arguments, "import-csv") else {
        return FAILED;
    };
    let text = match std::fs::read_to_string(&file) {
        Ok(text) => text,
        Err(error) => {
            eprintln!("{file}: {error}");
            return FAILED;
        }
    };
    let model = match tables::import(&text) {
        Ok(model) => model,
        Err(error) => {
            eprintln!("{file}: {error}");
            return FAILED;
        }
    };
    let document = nodris_io::ModelDocument {
        model,
        schema_version: nodris_io::SCHEMA_VERSION,
        modeling: None,
        unknown_root: Default::default(),
    };
    match write_model_document(&document) {
        Ok(text) => {
            if let Err(error) = std::fs::write(&out, text) {
                eprintln!("{out}: {error}");
                return FAILED;
            }
            0
        }
        Err(error) => {
            eprintln!("{out}: {error}");
            FAILED
        }
    }
}

/// Reads a document's model, reporting through the exit code.
fn read_model(file: &str) -> Result<nodris_core::model::Model, u8> {
    let text = std::fs::read_to_string(file).map_err(|error| {
        eprintln!("{file}: {error}");
        FAILED
    })?;
    let document = read_model_document(&text, ImportMode::Permissive).map_err(|error| {
        eprintln!("{file}: {error}");
        FAILED
    })?;
    Ok(document.document.model)
}

/// The input and `--out` of a command that converts one file to another.
fn two_paths(arguments: Vec<String>, command: &str) -> Option<(String, String)> {
    let mut file: Option<String> = None;
    let mut out: Option<String> = None;
    let mut remaining = arguments.into_iter();
    while let Some(argument) = remaining.next() {
        match argument.as_str() {
            "--out" => match remaining.next() {
                Some(path) => out = Some(path),
                None => {
                    eprintln!("--out needs a file name");
                    return None;
                }
            },
            other if other.starts_with("--") => {
                eprintln!("unknown option `{other}`");
                return None;
            }
            other => file = Some(other.to_string()),
        }
    }
    match (file, out) {
        (Some(file), Some(out)) => Some((file, out)),
        _ => {
            eprintln!("{command} needs an input and --out\n\n{USAGE}");
            None
        }
    }
}

/// `diff <left> <right>`.
///
/// Exits 1 when the models differ, so a script can use it as a check.
fn diff(arguments: Vec<String>) -> u8 {
    let files: Vec<String> = arguments
        .into_iter()
        .filter(|argument| !argument.starts_with("--"))
        .collect();
    if files.len() != 2 {
        eprintln!("diff needs two documents\n\n{USAGE}");
        return FAILED;
    }
    let mut models = Vec::with_capacity(2);
    for file in &files {
        let text = match std::fs::read_to_string(file) {
            Ok(text) => text,
            Err(error) => {
                eprintln!("{file}: {error}");
                return FAILED;
            }
        };
        match read_model_document(&text, ImportMode::Permissive) {
            Ok(read) => models.push(read.document.model),
            Err(error) => {
                eprintln!("{file}: {error}");
                return FAILED;
            }
        }
    }

    let changes = compare(&models[0], &models[1]);
    for change in &changes {
        println!("{change}");
    }
    if changes.is_empty() {
        0
    } else {
        1
    }
}

/// `fingerprint <file>`.
///
/// The model only: a result fingerprint needs a result, and a document holds
/// none. The library has both so a report can compare them.
fn fingerprint(arguments: Vec<String>) -> u8 {
    let Some(file) = arguments
        .into_iter()
        .find(|argument| !argument.starts_with("--"))
    else {
        eprintln!("fingerprint needs a document\n\n{USAGE}");
        return FAILED;
    };
    let text = match std::fs::read_to_string(&file) {
        Ok(text) => text,
        Err(error) => {
            eprintln!("{file}: {error}");
            return FAILED;
        }
    };
    let document = match read_model_document(&text, ImportMode::Permissive) {
        Ok(read) => read.document,
        Err(error) => {
            eprintln!("{file}: {error}");
            return FAILED;
        }
    };
    match model_fingerprint(&document) {
        Ok(value) => {
            println!("{value}");
            0
        }
        Err(error) => {
            eprintln!("{file}: {error}");
            FAILED
        }
    }
}

/// `migrate <file> --out FILE`.
///
/// Migration is a data-loss boundary, so the command refuses to write over the
/// file it read: a mistake there is unrecoverable, and a new file costs nothing.
fn migrate(arguments: Vec<String>) -> u8 {
    let mut file: Option<String> = None;
    let mut out: Option<String> = None;
    let mut remaining = arguments.into_iter();
    while let Some(argument) = remaining.next() {
        match argument.as_str() {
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

    let (Some(file), Some(out)) = (file, out) else {
        eprintln!("migrate needs a document and --out\n\n{USAGE}");
        return FAILED;
    };
    if same_file(&file, &out) {
        eprintln!("refusing to write over the input; choose another --out");
        return FAILED;
    }

    let text = match std::fs::read_to_string(&file) {
        Ok(text) => text,
        Err(error) => {
            eprintln!("{file}: {error}");
            return FAILED;
        }
    };
    let migration = match migrate_model_text(&text) {
        Ok(migration) => migration,
        Err(error) => {
            eprintln!("{file}: {error}");
            return FAILED;
        }
    };
    if let Err(error) = std::fs::write(&out, &migration.text) {
        eprintln!("{out}: {error}");
        return FAILED;
    }
    println!(
        "{}: v{} to v{}, {} note(s)",
        out,
        migration.from_version,
        migration.to_version,
        migration.notes.len()
    );
    0
}

/// True when two paths name the same file.
///
/// Canonicalising resolves `./a.json` against `a.json`; a path that does not
/// exist yet is compared as written, which is the best that can be done before
/// the write creates it.
fn same_file(left: &str, right: &str) -> bool {
    match (std::fs::canonicalize(left), std::fs::canonicalize(right)) {
        (Ok(left), Ok(right)) => left == right,
        _ => left == right,
    }
}

/// `design-check <file> --combination ID`.
///
/// The only thing this command can compute from a document alone is an elastic
/// eigenvalue: the model carries no section geometry and no yield strength, so
/// a resistance ratio would have to be invented. It therefore reports on the
/// indicative basis, which is what the contract is for.
fn design_check(arguments: Vec<String>) -> u8 {
    let mut file: Option<String> = None;
    let mut combination: Option<u32> = None;
    let mut remaining = arguments.into_iter();
    while let Some(argument) = remaining.next() {
        match argument.as_str() {
            "--combination" => match remaining.next().and_then(|id| id.parse().ok()) {
                Some(id) => combination = Some(id),
                None => {
                    eprintln!("--combination needs a number");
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

    let (Some(path), Some(combination)) = (file, combination) else {
        eprintln!("design-check needs a document and --combination\n\n{USAGE}");
        return FAILED;
    };
    let text = match std::fs::read_to_string(&path) {
        Ok(text) => text,
        Err(error) => {
            eprintln!("{path}: {error}");
            return FAILED;
        }
    };
    let document = match read_model_document(&text, ImportMode::Strict) {
        Ok(read) => read.document,
        Err(error) => {
            eprintln!("{path}: {error}");
            return FAILED;
        }
    };

    let combination = CombinationId::new(combination);
    let report = match analyze_buckling(&document.model, combination, BucklingOptions::default()) {
        Ok(buckling) => {
            let factor = buckling.modes()[0].factor();
            let mut report = DesignReport::new(DesignBasis::Indicative, "none");
            report.push(buckling_factor(
                factor,
                &format!("combination {}", combination.get()),
            ));
            report
        }
        Err(error) => {
            eprintln!("{path}: {error}");
            return FAILED;
        }
    };

    println!("basis: {}", report.basis().as_str());
    for check in report.checks() {
        println!(
            "{}: {}: {:.3}{}",
            check.status().as_str(),
            check.name(),
            check.utilisation(),
            match check.note() {
                Some(note) => format!(" ({note})"),
                None => String::new(),
            }
        );
    }
    0
}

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
