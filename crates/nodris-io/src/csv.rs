//! Model tables as CSV, and back again.
//!
//! CSV is the interchange path most users actually have: a spreadsheet, a
//! colleague's export, a list of nodes from a survey. It is also the format most
//! likely to drift, because a column order is invisible until something reads
//! it wrongly. So the column contract is stated once, in constants, and both
//! directions read from those constants rather than from their own idea of the
//! order.
//!
//! One file holds several tables. A line starting with `#` names the table that
//! follows, the next line is its header, and the rows run until the next name.
//! That keeps a model in one file while still saying what each block is:
//!
//! ```text
//! # nodes
//! id,x,y,z
//! 1,0,0,0
//! # materials
//! id,name,density,elasticModulus,poissonRatio
//! ```

use std::fmt;

use nodris_core::math::Real;
use nodris_core::model::{
    ElementKind, Material, MaterialId, Member, MemberId, Model, Node, NodeId, Section, SectionId,
};

/// Table names, in export order.
pub const TABLES: [&str; 4] = ["nodes", "materials", "sections", "members"];

/// The node table's columns.
pub const NODE_COLUMNS: [&str; 4] = ["id", "x", "y", "z"];

/// The material table's columns.
pub const MATERIAL_COLUMNS: [&str; 5] = ["id", "name", "density", "elasticModulus", "poissonRatio"];

/// The section table's columns.
pub const SECTION_COLUMNS: [&str; 8] = [
    "id",
    "name",
    "material",
    "area",
    "inertiaY",
    "inertiaZ",
    "torsionConstant",
    "warpingConstant",
];

/// The member table's columns.
pub const MEMBER_COLUMNS: [&str; 6] = ["id", "start", "end", "section", "rotation", "kind"];

/// Why a table set could not be read.
#[derive(Clone, Debug, PartialEq)]
pub struct CsvError {
    /// Line number, counting from one.
    pub line: usize,
    /// What went wrong.
    pub message: String,
}

impl fmt::Display for CsvError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.message)
    }
}

impl std::error::Error for CsvError {}

/// Writes the model's tables.
pub fn export(model: &Model) -> String {
    let mut out = String::new();

    out.push_str("# nodes\n");
    out.push_str(&NODE_COLUMNS.join(","));
    out.push('\n');
    for node in model.nodes() {
        out.push_str(&format!(
            "{},{},{},{}\n",
            node.id.get(),
            number(node.x),
            number(node.y),
            number(node.z)
        ));
    }

    out.push_str("# materials\n");
    out.push_str(&MATERIAL_COLUMNS.join(","));
    out.push('\n');
    for material in model.materials() {
        out.push_str(&format!(
            "{},{},{},{},{}\n",
            material.id.get(),
            quote(&material.name),
            number(material.density),
            number(material.elastic_modulus),
            number(material.poisson_ratio)
        ));
    }

    out.push_str("# sections\n");
    out.push_str(&SECTION_COLUMNS.join(","));
    out.push('\n');
    for section in model.sections() {
        out.push_str(&format!(
            "{},{},{},{},{},{},{},{}\n",
            section.id.get(),
            quote(&section.name),
            section.material.get(),
            number(section.area),
            number(section.inertia_y),
            number(section.inertia_z),
            number(section.torsion_constant),
            number(section.warping_constant)
        ));
    }

    out.push_str("# members\n");
    out.push_str(&MEMBER_COLUMNS.join(","));
    out.push('\n');
    for member in model.members() {
        out.push_str(&format!(
            "{},{},{},{},{},{}\n",
            member.id.get(),
            member.start.get(),
            member.end.get(),
            member.section.get(),
            number(member.rotation),
            kind_name(member.kind)
        ));
    }

    out
}

/// Reads a table set back into a model.
pub fn import(text: &str) -> Result<Model, CsvError> {
    let lines: Vec<&str> = text.lines().collect();
    let mut model = Model::new();
    let mut index = 0;

    while index < lines.len() {
        let name_line = lines[index].trim();
        if name_line.is_empty() {
            index += 1;
            continue;
        }
        let Some(name) = name_line.strip_prefix('#') else {
            return Err(CsvError {
                line: index + 1,
                message: format!("expected a table name starting with `#`, found `{name_line}`"),
            });
        };
        let name = name.trim();
        let expected = columns_of(name).ok_or_else(|| CsvError {
            line: index + 1,
            message: format!("unknown table `{name}`"),
        })?;
        index += 1;

        let header = lines.get(index).ok_or_else(|| CsvError {
            line: index,
            message: format!("table `{name}` has no header"),
        })?;
        let columns = split(header);
        if columns != expected {
            return Err(CsvError {
                line: index + 1,
                message: format!(
                    "table `{name}` has columns [{}], expected [{}]",
                    columns.join(", "),
                    expected.join(", ")
                ),
            });
        }
        index += 1;

        // Rows until the next table name or the end of the file.
        while index < lines.len() {
            let row = lines[index].trim();
            if row.is_empty() {
                index += 1;
                continue;
            }
            if row.starts_with('#') {
                break;
            }
            let values = split(row);
            if values.len() != expected.len() {
                return Err(CsvError {
                    line: index + 1,
                    message: format!(
                        "table `{name}` row has {} columns, expected {}",
                        values.len(),
                        expected.len()
                    ),
                });
            }
            add_row(&mut model, name, &values, index + 1)?;
            index += 1;
        }
    }
    Ok(model)
}

/// The columns a table must declare, in order.
fn columns_of(table: &str) -> Option<&'static [&'static str]> {
    match table {
        "nodes" => Some(&NODE_COLUMNS),
        "materials" => Some(&MATERIAL_COLUMNS),
        "sections" => Some(&SECTION_COLUMNS),
        "members" => Some(&MEMBER_COLUMNS),
        _ => None,
    }
}

fn add_row(model: &mut Model, table: &str, values: &[&str], line: usize) -> Result<(), CsvError> {
    let error = |message: String| CsvError { line, message };
    match table {
        "nodes" => {
            model
                .add_node(Node::new(
                    NodeId::new(integer(values[0], line)?),
                    real(values[1], line)?,
                    real(values[2], line)?,
                    real(values[3], line)?,
                ))
                .map_err(|issue| error(issue.to_string()))?;
        }
        "materials" => {
            model
                .add_material(Material::new(
                    MaterialId::new(integer(values[0], line)?),
                    unquote(values[1]),
                    real(values[2], line)?,
                    real(values[3], line)?,
                    real(values[4], line)?,
                ))
                .map_err(|issue| error(issue.to_string()))?;
        }
        "sections" => {
            model
                .add_section(Section::new(
                    SectionId::new(integer(values[0], line)?),
                    unquote(values[1]),
                    MaterialId::new(integer(values[2], line)?),
                    real(values[3], line)?,
                    real(values[4], line)?,
                    real(values[5], line)?,
                    real(values[6], line)?,
                    real(values[7], line)?,
                ))
                .map_err(|issue| error(issue.to_string()))?;
        }
        "members" => {
            let kind = match values[5] {
                "frame" => ElementKind::Frame,
                "truss" => ElementKind::Truss,
                other => {
                    return Err(error(format!(
                        "`{other}` is not a member kind; expected frame or truss"
                    )))
                }
            };
            model
                .add_member(Member::new(
                    MemberId::new(integer(values[0], line)?),
                    NodeId::new(integer(values[1], line)?),
                    NodeId::new(integer(values[2], line)?),
                    SectionId::new(integer(values[3], line)?),
                    real(values[4], line)?,
                    kind,
                ))
                .map_err(|issue| error(issue.to_string()))?;
        }
        other => return Err(error(format!("unknown table `{other}`"))),
    }
    Ok(())
}

/// Splits a line on the commas that are not inside quotes.
///
/// A quoted field keeps its quotes here; [`unquote`] removes them once the
/// field is known to be a string rather than a number.
fn split(line: &str) -> Vec<&str> {
    let bytes = line.as_bytes();
    let mut fields = Vec::new();
    let mut start = 0;
    let mut in_quotes = false;
    for (index, byte) in bytes.iter().enumerate() {
        match byte {
            b'"' => in_quotes = !in_quotes,
            b',' if !in_quotes => {
                fields.push(line[start..index].trim());
                start = index + 1;
            }
            _ => {}
        }
    }
    fields.push(line[start..].trim());
    fields
}

fn integer(text: &str, line: usize) -> Result<u32, CsvError> {
    text.parse().map_err(|_| CsvError {
        line,
        message: format!("`{text}` is not an integer"),
    })
}

fn real(text: &str, line: usize) -> Result<Real, CsvError> {
    text.parse().map_err(|_| CsvError {
        line,
        message: format!("`{text}` is not a number"),
    })
}

fn number(value: Real) -> String {
    if value == 0.0 {
        "0".to_string()
    } else if value.fract() == 0.0 && value.abs() < 1.0e15 {
        format!("{}", value as i64)
    } else {
        format!("{value}")
    }
}

/// Quotes a field that contains a comma or a quote.
fn quote(text: &str) -> String {
    if text.contains(',') || text.contains('"') {
        format!("\"{}\"", text.replace('"', "\"\""))
    } else {
        text.to_string()
    }
}

fn unquote(text: &str) -> String {
    if text.len() >= 2 && text.starts_with('"') && text.ends_with('"') {
        text[1..text.len() - 1].replace("\"\"", "\"")
    } else {
        text.to_string()
    }
}

fn kind_name(kind: ElementKind) -> &'static str {
    match kind {
        ElementKind::Frame => "frame",
        ElementKind::Truss => "truss",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn model() -> Model {
        let mut model = Model::new();
        model
            .add_material(Material::from_mpa(
                MaterialId::new(1),
                "S355",
                7850.0,
                210_000.0,
                0.3,
            ))
            .unwrap();
        model
            .add_section(Section::new(
                SectionId::new(2),
                "IPE 300",
                MaterialId::new(1),
                5.38e-3,
                8.356e-5,
                6.04e-6,
                2.01e-7,
                1.0e-7,
            ))
            .unwrap();
        model
            .add_node(Node::new(NodeId::new(1), 0.0, 0.0, 0.0))
            .unwrap();
        model
            .add_node(Node::new(NodeId::new(2), 4.0, 0.0, 1.5))
            .unwrap();
        model
            .add_member(Member::new(
                MemberId::new(3),
                NodeId::new(1),
                NodeId::new(2),
                SectionId::new(2),
                0.0,
                ElementKind::Frame,
            ))
            .unwrap();
        model
    }

    #[test]
    fn the_header_is_the_documented_contract() {
        let text = export(&model());
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "# nodes");
        assert_eq!(lines[1], NODE_COLUMNS.join(","));
        assert!(lines.contains(&"# materials"));
        assert!(text.contains(&MATERIAL_COLUMNS.join(",")));
        assert!(text.contains(&SECTION_COLUMNS.join(",")));
        assert!(text.contains(&MEMBER_COLUMNS.join(",")));
    }

    #[test]
    fn a_model_round_trips_through_the_tables() {
        let original = model();
        let text = export(&original);
        let read = import(&text).expect("the exported text imports");

        assert_eq!(read.nodes(), original.nodes());
        assert_eq!(read.materials(), original.materials());
        assert_eq!(read.sections(), original.sections());
        assert_eq!(read.members(), original.members());
    }

    #[test]
    fn the_export_is_a_fixed_point() {
        let first = export(&model());
        let second = export(&import(&first).expect("round trip"));
        assert_eq!(first, second);
    }

    #[test]
    fn a_row_with_the_wrong_column_count_is_refused() {
        let text = "# nodes\nid,x,y,z\n1,0,0\n";
        let error = import(text).expect_err("three columns");
        assert_eq!(error.line, 3);
        assert!(error.message.contains("3 columns"), "{error}");
    }

    #[test]
    fn a_header_that_does_not_match_the_contract_is_refused() {
        let text = "# nodes\nid,x,y\n1,0,0\n";
        let error = import(text).expect_err("the header is short");
        assert_eq!(error.line, 2);
        assert!(error.message.contains("expected [id, x, y, z]"), "{error}");
    }

    #[test]
    fn an_unknown_table_is_refused() {
        let text = "# beams\nid\n1\n";
        let error = import(text).expect_err("no such table");
        assert!(error.message.contains("unknown table"), "{error}");
    }

    #[test]
    fn a_name_with_a_comma_survives_the_round_trip() {
        let mut model = Model::new();
        model
            .add_material(Material::new(
                MaterialId::new(1),
                "S355, mill cert",
                7850.0,
                210_000.0,
                0.3,
            ))
            .unwrap();
        let text = export(&model);
        let read = import(&text).expect("a quoted field imports");
        assert_eq!(read.materials()[0].name, "S355, mill cert");
    }
}
