//! The modeling document: what generates the model, kept beside it.
//!
//! A generated frame is geometry with a story, a grid and a rule behind it.
//! Storing the rule lets the model be regenerated, and keeping it in its own
//! document keeps it out of the way: a model that was drawn by hand carries no
//! modeling section at all, and one that was generated can still be edited by
//! hand afterwards.
//!
//! This layer is a generator, not a second model. It holds no nodes, no
//! elements and no results; expansion into the model is a separate step. The
//! document is versioned so a later rule set can be read without guessing which
//! one produced a file.

use std::fmt;

use crate::math::Real;
use crate::model::{AreaKind, ElementKind, MaterialId, Model, SectionId};

/// Version this build writes.
pub const MODELING_VERSION: u32 = 1;

/// Why a modeling document cannot be used as written.
#[derive(Clone, Debug, PartialEq)]
pub enum ModelingError {
    /// The document declares a version this build does not read.
    UnsupportedVersion {
        /// The version found.
        version: u32,
    },
    /// Two objects of one kind share an id.
    DuplicateId {
        /// What kind of object it is.
        kind: &'static str,
        /// The id that appears twice.
        id: u32,
    },
    /// A generator names a grid the document does not hold.
    UnknownGrid {
        /// The generator's id.
        generator: u32,
        /// The grid it names.
        grid: u32,
    },
    /// A generator names a story the document does not hold.
    UnknownStory {
        /// The generator's id.
        generator: u32,
        /// The story it names.
        story: u32,
    },
    /// A generator names a section or material the model does not hold.
    UnknownReference {
        /// The generator's id.
        generator: u32,
        /// What it names.
        what: &'static str,
        /// The id it names.
        id: u32,
    },
}

impl fmt::Display for ModelingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedVersion { version } => write!(
                f,
                "modeling document version {version} is not supported by this build"
            ),
            Self::DuplicateId { kind, id } => write!(f, "{kind} {id} appears twice"),
            Self::UnknownGrid { generator, grid } => {
                write!(
                    f,
                    "generator {generator} names grid {grid}, which is not there"
                )
            }
            Self::UnknownStory { generator, story } => write!(
                f,
                "generator {generator} names story {story}, which is not there"
            ),
            Self::UnknownReference {
                generator,
                what,
                id,
            } => write!(
                f,
                "generator {generator} names {what} {id}, which is not there"
            ),
        }
    }
}

impl std::error::Error for ModelingError {}

/// A set of axis positions a generator places objects on.
#[derive(Clone, Debug, PartialEq)]
pub struct Grid {
    /// Stable document id.
    pub id: u32,
    /// Human-facing name.
    pub name: String,
    /// Axis positions along X, in metres.
    pub x: Vec<Real>,
    /// Axis positions along Y, in metres.
    pub y: Vec<Real>,
    /// Axis positions along Z, in metres.
    pub z: Vec<Real>,
}

impl Grid {
    /// Creates a grid from axis positions.
    pub fn new(id: u32, name: impl Into<String>, x: Vec<Real>, y: Vec<Real>, z: Vec<Real>) -> Self {
        Self {
            id,
            name: name.into(),
            x,
            y,
            z,
        }
    }
}

/// One level a generator can place objects at.
#[derive(Clone, Debug, PartialEq)]
pub struct Story {
    /// Stable document id.
    pub id: u32,
    /// Human-facing name.
    pub name: String,
    /// Level elevation in metres.
    pub elevation: Real,
}

impl Story {
    /// Creates a story at an elevation.
    pub fn new(id: u32, name: impl Into<String>, elevation: Real) -> Self {
        Self {
            id,
            name: name.into(),
            elevation,
        }
    }
}

/// A column line generated between two stories on a grid.
#[derive(Clone, Debug, PartialEq)]
pub struct FrameGenerator {
    /// Stable document id.
    pub id: u32,
    /// Human-facing name.
    pub name: String,
    /// Grid the columns stand on.
    pub grid: u32,
    /// Story the columns start at.
    pub from_story: u32,
    /// Story the columns reach.
    pub to_story: u32,
    /// Section the generated members use.
    pub section: u32,
    /// Whether the members carry moment.
    pub kind: ElementKind,
}

impl FrameGenerator {
    /// Creates a column generator.
    pub fn new(
        id: u32,
        name: impl Into<String>,
        grid: u32,
        from_story: u32,
        to_story: u32,
        section: u32,
        kind: ElementKind,
    ) -> Self {
        Self {
            id,
            name: name.into(),
            grid,
            from_story,
            to_story,
            section,
            kind,
        }
    }
}

/// How a bracing generator arranges its diagonals.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BracingPattern {
    /// Two diagonals crossing the bay.
    Cross,
    /// A single diagonal.
    Single,
    /// A chevron meeting at mid-height.
    Chevron,
}

impl BracingPattern {
    /// The name used in the document.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Cross => "cross",
            Self::Single => "single",
            Self::Chevron => "chevron",
        }
    }

    /// Parses a document name.
    pub fn parse(text: &str) -> Option<Self> {
        match text {
            "cross" => Some(Self::Cross),
            "single" => Some(Self::Single),
            "chevron" => Some(Self::Chevron),
            _ => None,
        }
    }
}

/// Bracing generated between two stories on a grid.
#[derive(Clone, Debug, PartialEq)]
pub struct BracingGenerator {
    /// Stable document id.
    pub id: u32,
    /// Human-facing name.
    pub name: String,
    /// Grid the bracing stands on.
    pub grid: u32,
    /// Story the bracing starts at.
    pub from_story: u32,
    /// Story the bracing reaches.
    pub to_story: u32,
    /// Section the generated diagonals use.
    pub section: u32,
    /// How the diagonals are arranged.
    pub pattern: BracingPattern,
}

/// A surface generated on a grid at one story.
#[derive(Clone, Debug, PartialEq)]
pub struct AreaGenerator {
    /// Stable document id.
    pub id: u32,
    /// Human-facing name.
    pub name: String,
    /// Grid the surface spans.
    pub grid: u32,
    /// Story the surface sits at.
    pub story: u32,
    /// Material the surface is made of.
    pub material: MaterialId,
    /// Thickness in metres.
    pub thickness: Real,
    /// Whether the surface is a shell or a membrane.
    pub kind: AreaKind,
}

/// Everything the modeling layer knows about a model.
#[derive(Clone, Debug, PartialEq)]
pub struct ModelingDocument {
    /// Version of the rule set.
    pub version: u32,
    /// Grids the generators place objects on.
    pub grids: Vec<Grid>,
    /// Levels the generators place objects at.
    pub stories: Vec<Story>,
    /// Column and beam lines.
    pub frames: Vec<FrameGenerator>,
    /// Diagonal bracing.
    pub bracing: Vec<BracingGenerator>,
    /// Surfaces.
    pub areas: Vec<AreaGenerator>,
}

impl Default for ModelingDocument {
    fn default() -> Self {
        Self::new()
    }
}

impl ModelingDocument {
    /// An empty document at the current version.
    pub fn new() -> Self {
        Self {
            version: MODELING_VERSION,
            grids: Vec::new(),
            stories: Vec::new(),
            frames: Vec::new(),
            bracing: Vec::new(),
            areas: Vec::new(),
        }
    }

    /// True when the document generates nothing.
    pub fn is_empty(&self) -> bool {
        self.grids.is_empty()
            && self.stories.is_empty()
            && self.frames.is_empty()
            && self.bracing.is_empty()
            && self.areas.is_empty()
    }

    /// Checks the document against itself and against the model it will expand
    /// into.
    ///
    /// A generator that names a grid, a story, a section or a material that is
    /// not there would expand to nothing and look like a document that was
    /// ignored, so it is refused here instead.
    pub fn validate(&self, model: &Model) -> Result<(), ModelingError> {
        if self.version != MODELING_VERSION {
            return Err(ModelingError::UnsupportedVersion {
                version: self.version,
            });
        }

        check_unique("grid", self.grids.iter().map(|grid| grid.id))?;
        check_unique("story", self.stories.iter().map(|story| story.id))?;
        check_unique("frame", self.frames.iter().map(|frame| frame.id))?;
        check_unique("bracing", self.bracing.iter().map(|bracing| bracing.id))?;
        check_unique("area", self.areas.iter().map(|area| area.id))?;

        let grid_ids: Vec<u32> = self.grids.iter().map(|grid| grid.id).collect();
        let story_ids: Vec<u32> = self.stories.iter().map(|story| story.id).collect();
        let index = model.index();

        for frame in &self.frames {
            require_grid(&grid_ids, frame.id, frame.grid)?;
            require_story(&story_ids, frame.id, frame.from_story)?;
            require_story(&story_ids, frame.id, frame.to_story)?;
            if index.section(SectionId::new(frame.section)).is_none() {
                return Err(ModelingError::UnknownReference {
                    generator: frame.id,
                    what: "section",
                    id: frame.section,
                });
            }
        }
        for bracing in &self.bracing {
            require_grid(&grid_ids, bracing.id, bracing.grid)?;
            require_story(&story_ids, bracing.id, bracing.from_story)?;
            require_story(&story_ids, bracing.id, bracing.to_story)?;
            if index.section(SectionId::new(bracing.section)).is_none() {
                return Err(ModelingError::UnknownReference {
                    generator: bracing.id,
                    what: "section",
                    id: bracing.section,
                });
            }
        }
        for area in &self.areas {
            require_grid(&grid_ids, area.id, area.grid)?;
            require_story(&story_ids, area.id, area.story)?;
            if index.material(area.material).is_none() {
                return Err(ModelingError::UnknownReference {
                    generator: area.id,
                    what: "material",
                    id: area.material.get(),
                });
            }
        }
        Ok(())
    }
}

fn check_unique(kind: &'static str, ids: impl Iterator<Item = u32>) -> Result<(), ModelingError> {
    let mut seen = Vec::new();
    for id in ids {
        if seen.contains(&id) {
            return Err(ModelingError::DuplicateId { kind, id });
        }
        seen.push(id);
    }
    Ok(())
}

fn require_grid(grids: &[u32], generator: u32, grid: u32) -> Result<(), ModelingError> {
    if grids.contains(&grid) {
        Ok(())
    } else {
        Err(ModelingError::UnknownGrid { generator, grid })
    }
}

fn require_story(stories: &[u32], generator: u32, story: u32) -> Result<(), ModelingError> {
    if stories.contains(&story) {
        Ok(())
    } else {
        Err(ModelingError::UnknownStory { generator, story })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Material, MaterialId, Model, Section, SectionId};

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
    }

    fn document() -> ModelingDocument {
        let mut document = ModelingDocument::new();
        document.grids.push(Grid::new(
            1,
            "primary",
            vec![0.0, 4.0],
            vec![0.0, 4.0],
            vec![0.0],
        ));
        document.stories.push(Story::new(1, "ground", 0.0));
        document.stories.push(Story::new(2, "first", 3.0));
        document.frames.push(FrameGenerator::new(
            1,
            "columns",
            1,
            1,
            2,
            2,
            ElementKind::Frame,
        ));
        document
    }

    #[test]
    fn an_empty_document_generates_nothing() {
        assert!(ModelingDocument::new().is_empty());
        assert_eq!(ModelingDocument::new().version, MODELING_VERSION);
        assert!(document().validate(&model()).is_ok());
    }

    #[test]
    fn a_generator_without_its_grid_is_refused() {
        let mut document = document();
        document.frames[0].grid = 99;
        assert_eq!(
            document.validate(&model()),
            Err(ModelingError::UnknownGrid {
                generator: 1,
                grid: 99,
            })
        );
    }

    #[test]
    fn a_generator_without_its_story_is_refused() {
        let mut document = document();
        document.frames[0].to_story = 99;
        assert_eq!(
            document.validate(&model()),
            Err(ModelingError::UnknownStory {
                generator: 1,
                story: 99,
            })
        );
    }

    #[test]
    fn a_generator_without_its_section_is_refused() {
        let mut document = document();
        document.frames[0].section = 99;
        assert_eq!(
            document.validate(&model()),
            Err(ModelingError::UnknownReference {
                generator: 1,
                what: "section",
                id: 99,
            })
        );
    }

    #[test]
    fn duplicate_ids_are_refused() {
        let mut document = document();
        document
            .grids
            .push(Grid::new(1, "again", vec![0.0], vec![0.0], vec![0.0]));
        assert_eq!(
            document.validate(&model()),
            Err(ModelingError::DuplicateId {
                kind: "grid",
                id: 1,
            })
        );
    }

    #[test]
    fn a_later_version_is_refused() {
        let mut document = document();
        document.version = MODELING_VERSION + 1;
        assert_eq!(
            document.validate(&model()),
            Err(ModelingError::UnsupportedVersion {
                version: MODELING_VERSION + 1,
            })
        );
    }

    #[test]
    fn bracing_patterns_round_trip_through_their_names() {
        for pattern in [
            BracingPattern::Cross,
            BracingPattern::Single,
            BracingPattern::Chevron,
        ] {
            assert_eq!(BracingPattern::parse(pattern.as_str()), Some(pattern));
        }
        assert_eq!(BracingPattern::parse("zigzag"), None);
    }
}
