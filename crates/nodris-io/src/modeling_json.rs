//! Maps the optional modeling section onto the generator document.
//!
//! The section is optional in every sense: a v1 document without it is still a
//! v1 document, and a document with it round-trips without the model growing a
//! second copy of anything. The field spellings here are the wire contract and
//! are checked against the published schema by the same drift test as the rest.

use nodris_core::model::{AreaKind, ElementKind, MaterialId};
use nodris_core::modeling::{
    AreaGenerator, BracingGenerator, BracingPattern, FrameGenerator, Grid, ModelingDocument, Story,
    MODELING_VERSION,
};
use serde_json::{Map, Value};

use crate::interchange::{check_keys, ImportMode, ImportNote, InterchangeError};
use crate::model_json::{array_field, f64_field, object, str_field, u32_field};

pub(crate) const MODELING_KEYS: &[&str] =
    &["version", "grids", "stories", "frames", "bracing", "areas"];
pub(crate) const GRID_KEYS: &[&str] = &["id", "name", "x", "y", "z"];
pub(crate) const STORY_KEYS: &[&str] = &["id", "name", "elevation"];
pub(crate) const FRAME_KEYS: &[&str] = &[
    "id",
    "name",
    "grid",
    "fromStory",
    "toStory",
    "section",
    "kind",
];
pub(crate) const BRACING_KEYS: &[&str] = &[
    "id",
    "name",
    "grid",
    "fromStory",
    "toStory",
    "section",
    "pattern",
];
pub(crate) const AREA_KEYS: &[&str] = &[
    "id",
    "name",
    "grid",
    "story",
    "material",
    "thickness",
    "kind",
];

/// Reads the optional modeling section.
pub(crate) fn read_modeling(
    value: &Value,
    path: &str,
    mode: ImportMode,
    notes: &mut Vec<ImportNote>,
) -> Result<ModelingDocument, InterchangeError> {
    let section = object(value, path)?;
    check_keys(section, path, MODELING_KEYS, mode, notes)?;

    let version = u32_field(section, path, "version")?;
    if version != MODELING_VERSION {
        return Err(InterchangeError::ExpectedType {
            path: format!("{path}.version"),
            expected: "the modeling version this build reads",
        });
    }

    let mut document = ModelingDocument::new();
    for (position, item) in array_field(section, path, "grids")?.iter().enumerate() {
        let path = format!("{path}.grids[{position}]");
        let grid = object(item, &path)?;
        check_keys(grid, &path, GRID_KEYS, mode, notes)?;
        document.grids.push(Grid::new(
            u32_field(grid, &path, "id")?,
            str_field(grid, &path, "name")?,
            number_array(grid, &path, "x")?,
            number_array(grid, &path, "y")?,
            number_array(grid, &path, "z")?,
        ));
    }
    for (position, item) in array_field(section, path, "stories")?.iter().enumerate() {
        let path = format!("{path}.stories[{position}]");
        let story = object(item, &path)?;
        check_keys(story, &path, STORY_KEYS, mode, notes)?;
        document.stories.push(Story::new(
            u32_field(story, &path, "id")?,
            str_field(story, &path, "name")?,
            f64_field(story, &path, "elevation")?,
        ));
    }
    for (position, item) in array_field(section, path, "frames")?.iter().enumerate() {
        let path = format!("{path}.frames[{position}]");
        let frame = object(item, &path)?;
        check_keys(frame, &path, FRAME_KEYS, mode, notes)?;
        document.frames.push(FrameGenerator::new(
            u32_field(frame, &path, "id")?,
            str_field(frame, &path, "name")?,
            u32_field(frame, &path, "grid")?,
            u32_field(frame, &path, "fromStory")?,
            u32_field(frame, &path, "toStory")?,
            u32_field(frame, &path, "section")?,
            element_kind(str_field(frame, &path, "kind")?, &path)?,
        ));
    }
    for (position, item) in array_field(section, path, "bracing")?.iter().enumerate() {
        let path = format!("{path}.bracing[{position}]");
        let bracing = object(item, &path)?;
        check_keys(bracing, &path, BRACING_KEYS, mode, notes)?;
        document.bracing.push(BracingGenerator {
            id: u32_field(bracing, &path, "id")?,
            name: str_field(bracing, &path, "name")?.to_string(),
            grid: u32_field(bracing, &path, "grid")?,
            from_story: u32_field(bracing, &path, "fromStory")?,
            to_story: u32_field(bracing, &path, "toStory")?,
            section: u32_field(bracing, &path, "section")?,
            pattern: BracingPattern::parse(str_field(bracing, &path, "pattern")?).ok_or_else(
                || InterchangeError::ExpectedType {
                    path: format!("{path}.pattern"),
                    expected: "a bracing pattern",
                },
            )?,
        });
    }
    for (position, item) in array_field(section, path, "areas")?.iter().enumerate() {
        let path = format!("{path}.areas[{position}]");
        let area = object(item, &path)?;
        check_keys(area, &path, AREA_KEYS, mode, notes)?;
        document.areas.push(AreaGenerator {
            id: u32_field(area, &path, "id")?,
            name: str_field(area, &path, "name")?.to_string(),
            grid: u32_field(area, &path, "grid")?,
            story: u32_field(area, &path, "story")?,
            material: MaterialId::new(u32_field(area, &path, "material")?),
            thickness: f64_field(area, &path, "thickness")?,
            kind: area_kind(str_field(area, &path, "kind")?, &path)?,
        });
    }
    Ok(document)
}

/// Builds the JSON object for the modeling section.
pub(crate) fn modeling_to_value(document: &ModelingDocument) -> Value {
    let mut root = Map::new();
    root.insert("version".to_string(), Value::from(document.version));

    root.insert(
        "grids".to_string(),
        Value::Array(
            document
                .grids
                .iter()
                .map(|grid| {
                    let mut object = Map::new();
                    object.insert("id".to_string(), Value::from(grid.id));
                    object.insert("name".to_string(), Value::from(grid.name.clone()));
                    object.insert("x".to_string(), numbers(&grid.x));
                    object.insert("y".to_string(), numbers(&grid.y));
                    object.insert("z".to_string(), numbers(&grid.z));
                    Value::Object(object)
                })
                .collect(),
        ),
    );
    root.insert(
        "stories".to_string(),
        Value::Array(
            document
                .stories
                .iter()
                .map(|story| {
                    let mut object = Map::new();
                    object.insert("id".to_string(), Value::from(story.id));
                    object.insert("name".to_string(), Value::from(story.name.clone()));
                    object.insert("elevation".to_string(), Value::from(story.elevation));
                    Value::Object(object)
                })
                .collect(),
        ),
    );
    root.insert(
        "frames".to_string(),
        Value::Array(
            document
                .frames
                .iter()
                .map(|frame| {
                    let mut object = Map::new();
                    object.insert("id".to_string(), Value::from(frame.id));
                    object.insert("name".to_string(), Value::from(frame.name.clone()));
                    object.insert("grid".to_string(), Value::from(frame.grid));
                    object.insert("fromStory".to_string(), Value::from(frame.from_story));
                    object.insert("toStory".to_string(), Value::from(frame.to_story));
                    object.insert("section".to_string(), Value::from(frame.section));
                    object.insert("kind".to_string(), Value::from(kind_name(frame.kind)));
                    Value::Object(object)
                })
                .collect(),
        ),
    );
    root.insert(
        "bracing".to_string(),
        Value::Array(
            document
                .bracing
                .iter()
                .map(|bracing| {
                    let mut object = Map::new();
                    object.insert("id".to_string(), Value::from(bracing.id));
                    object.insert("name".to_string(), Value::from(bracing.name.clone()));
                    object.insert("grid".to_string(), Value::from(bracing.grid));
                    object.insert("fromStory".to_string(), Value::from(bracing.from_story));
                    object.insert("toStory".to_string(), Value::from(bracing.to_story));
                    object.insert("section".to_string(), Value::from(bracing.section));
                    object.insert("pattern".to_string(), Value::from(bracing.pattern.as_str()));
                    Value::Object(object)
                })
                .collect(),
        ),
    );
    root.insert(
        "areas".to_string(),
        Value::Array(
            document
                .areas
                .iter()
                .map(|area| {
                    let mut object = Map::new();
                    object.insert("id".to_string(), Value::from(area.id));
                    object.insert("name".to_string(), Value::from(area.name.clone()));
                    object.insert("grid".to_string(), Value::from(area.grid));
                    object.insert("story".to_string(), Value::from(area.story));
                    object.insert("material".to_string(), Value::from(area.material.get()));
                    object.insert("thickness".to_string(), Value::from(area.thickness));
                    object.insert("kind".to_string(), Value::from(area_kind_name(area.kind)));
                    Value::Object(object)
                })
                .collect(),
        ),
    );
    Value::Object(root)
}

fn numbers(values: &[f64]) -> Value {
    Value::Array(values.iter().map(|value| Value::from(*value)).collect())
}

fn number_array(
    object: &Map<String, Value>,
    path: &str,
    key: &str,
) -> Result<Vec<f64>, InterchangeError> {
    let values = array_field(object, path, key)?;
    values
        .iter()
        .enumerate()
        .map(|(position, value)| {
            value
                .as_f64()
                .ok_or_else(|| InterchangeError::ExpectedType {
                    path: format!("{path}.{key}[{position}]"),
                    expected: "number",
                })
        })
        .collect()
}

fn kind_name(kind: ElementKind) -> &'static str {
    match kind {
        ElementKind::Frame => "frame",
        ElementKind::Truss => "truss",
    }
}

fn element_kind(text: &str, path: &str) -> Result<ElementKind, InterchangeError> {
    match text {
        "frame" => Ok(ElementKind::Frame),
        "truss" => Ok(ElementKind::Truss),
        _ => Err(InterchangeError::ExpectedType {
            path: format!("{path}.kind"),
            expected: "a member kind",
        }),
    }
}

fn area_kind_name(kind: AreaKind) -> &'static str {
    match kind {
        AreaKind::Shell => "shell",
        AreaKind::Membrane => "membrane",
        AreaKind::Plate => "plate",
    }
}

fn area_kind(text: &str, path: &str) -> Result<AreaKind, InterchangeError> {
    match text {
        "shell" => Ok(AreaKind::Shell),
        "membrane" => Ok(AreaKind::Membrane),
        "plate" => Ok(AreaKind::Plate),
        _ => Err(InterchangeError::ExpectedType {
            path: format!("{path}.kind"),
            expected: "an area kind",
        }),
    }
}
