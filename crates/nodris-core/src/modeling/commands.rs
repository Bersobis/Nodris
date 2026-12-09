//! The commands that make a generated frame into a model.
//!
//! Geometry alone is not a model: a column needs a section, a section needs a
//! material, and a load needs a case. These commands create those objects and
//! resolve their references by id or by name, so a document can say
//! "S355" and still find the material after a file has been round-tripped and
//! renumbered.
//!
//! A command is deliberately dumb: it creates the object it names and returns
//! its id. Whether that object should already exist is a question for the
//! caller, and `Model::add_*` already refuses a duplicate id.

use crate::math::Real;
use crate::model::{LoadCase, LoadCaseId, Material, MaterialId, Model, Section, SectionId};

use super::ModelingError;

/// A reference to an object by numeric id or by name.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Reference {
    /// The object's document id.
    Id(u32),
    /// The object's name, matched exactly.
    Name(String),
}

impl Reference {
    /// Finds the material this reference names, if the model holds it.
    pub fn material(&self, model: &Model) -> Option<MaterialId> {
        match self {
            Self::Id(id) => {
                let id = MaterialId::new(*id);
                model
                    .materials()
                    .iter()
                    .any(|material| material.id == id)
                    .then_some(id)
            }
            Self::Name(name) => model
                .materials()
                .iter()
                .find(|material| &material.name == name)
                .map(|material| material.id),
        }
    }

    /// Finds the section this reference names, if the model holds it.
    pub fn section(&self, model: &Model) -> Option<SectionId> {
        match self {
            Self::Id(id) => {
                let id = SectionId::new(*id);
                model
                    .sections()
                    .iter()
                    .any(|section| section.id == id)
                    .then_some(id)
            }
            Self::Name(name) => model
                .sections()
                .iter()
                .find(|section| &section.name == name)
                .map(|section| section.id),
        }
    }

    /// The reference as it reads in a document.
    pub fn render(&self) -> String {
        match self {
            Self::Id(id) => id.to_string(),
            Self::Name(name) => name.clone(),
        }
    }
}

/// Creates a material.
#[derive(Clone, Debug, PartialEq)]
pub struct MaterialCommand {
    /// Document id the material takes.
    pub id: u32,
    /// Name later references can use.
    pub name: String,
    /// Mass density in kg/m³.
    pub density: Real,
    /// Elastic modulus in kN/m².
    pub elastic_modulus: Real,
    /// Poisson ratio.
    pub poisson_ratio: Real,
}

impl MaterialCommand {
    /// Creates a material command from SI values.
    pub fn new(
        id: u32,
        name: impl Into<String>,
        density: Real,
        elastic_modulus: Real,
        poisson_ratio: Real,
    ) -> Self {
        Self {
            id,
            name: name.into(),
            density,
            elastic_modulus,
            poisson_ratio,
        }
    }
}

/// Creates a section and assigns it a material.
#[derive(Clone, Debug, PartialEq)]
pub struct SectionCommand {
    /// Document id the section takes.
    pub id: u32,
    /// Name later references can use.
    pub name: String,
    /// Material the section is made of, by id or by name.
    pub material: Reference,
    /// Area in m².
    pub area: Real,
    /// Second moment about the local y axis, in m⁴.
    pub inertia_y: Real,
    /// Second moment about the local z axis, in m⁴.
    pub inertia_z: Real,
    /// Torsional constant in m⁴.
    pub torsion_constant: Real,
    /// Warping constant in m⁶.
    pub warping_constant: Real,
}

/// Creates a load case.
#[derive(Clone, Debug, PartialEq)]
pub struct CaseCommand {
    /// Document id the case takes.
    pub id: u32,
    /// Name of the case.
    pub name: String,
    /// Whether the case carries self-weight.
    pub self_weight: bool,
}

impl CaseCommand {
    /// Creates a case command.
    pub fn new(id: u32, name: impl Into<String>) -> Self {
        Self {
            id,
            name: name.into(),
            self_weight: false,
        }
    }

    /// Makes the case carry self-weight.
    pub fn with_self_weight(mut self) -> Self {
        self.self_weight = true;
        self
    }
}

/// Adds a material to the model and returns its id.
pub fn apply_material(
    model: &mut Model,
    command: &MaterialCommand,
) -> Result<MaterialId, ModelingError> {
    let id = MaterialId::new(command.id);
    model.add_material(Material::new(
        id,
        command.name.clone(),
        command.density,
        command.elastic_modulus,
        command.poisson_ratio,
    ))?;
    Ok(id)
}

/// Adds a section to the model, resolving its material, and returns its id.
pub fn apply_section(
    model: &mut Model,
    command: &SectionCommand,
) -> Result<SectionId, ModelingError> {
    let material = command
        .material
        .material(model)
        .ok_or(ModelingError::UnknownReference {
            generator: command.id,
            what: "material",
            id: match &command.material {
                Reference::Id(id) => *id,
                Reference::Name(_) => 0,
            },
        })?;
    let id = SectionId::new(command.id);
    model.add_section(Section::new(
        id,
        command.name.clone(),
        material,
        command.area,
        command.inertia_y,
        command.inertia_z,
        command.torsion_constant,
        command.warping_constant,
    ))?;
    Ok(id)
}

/// Adds a load case to the model and returns its id.
pub fn apply_case(model: &mut Model, command: &CaseCommand) -> Result<LoadCaseId, ModelingError> {
    let id = LoadCaseId::new(command.id);
    let mut case = LoadCase::new(id, command.name.clone());
    if command.self_weight {
        case = case.with_self_weight();
    }
    model.add_load_case(case)?;
    Ok(id)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::{assemble_stiffness, solve, ElementSet};
    use crate::model::{
        Combination, CombinationId, ElementKind, Load, LoadCaseId, Member, NodalLoad, NodeId,
        Restraints, Support, SupportDefinition, SupportDefinitionId,
    };
    use crate::modeling::{expand, FrameGenerator, Grid, ModelingDocument, Story};

    fn steel() -> MaterialCommand {
        MaterialCommand::new(1, "S355", 7850.0, 210_000.0, 0.3)
    }

    fn ipe() -> SectionCommand {
        SectionCommand {
            id: 2,
            name: "IPE 300".to_string(),
            material: Reference::Name("S355".to_string()),
            area: 5.38e-3,
            inertia_y: 8.356e-5,
            inertia_z: 6.04e-6,
            torsion_constant: 2.01e-7,
            warping_constant: 1.0e-7,
        }
    }

    #[test]
    fn a_section_resolves_its_material_by_name() {
        let mut model = Model::new();
        apply_material(&mut model, &steel()).expect("a fresh material");
        let id = apply_section(&mut model, &ipe()).expect("the material is there");
        assert_eq!(id, SectionId::new(2));
        assert_eq!(model.sections()[0].material, MaterialId::new(1));
    }

    #[test]
    fn a_section_without_its_material_is_refused() {
        let mut model = Model::new();
        assert!(matches!(
            apply_section(&mut model, &ipe()),
            Err(ModelingError::UnknownReference {
                what: "material",
                ..
            })
        ));
        assert!(model.sections().is_empty());
    }

    #[test]
    fn a_material_can_be_found_by_id_as_well_as_by_name() {
        let mut model = Model::new();
        apply_material(&mut model, &steel()).expect("a fresh material");
        assert_eq!(Reference::Id(1).material(&model), Some(MaterialId::new(1)));
        assert_eq!(
            Reference::Name("S355".to_string()).material(&model),
            Some(MaterialId::new(1))
        );
        assert_eq!(Reference::Name("S275".to_string()).material(&model), None);
        assert_eq!(Reference::Id(9).material(&model), None);
    }

    #[test]
    fn a_case_keeps_its_self_weight_flag() {
        let mut model = Model::new();
        let id = apply_case(&mut model, &CaseCommand::new(1, "DEAD").with_self_weight())
            .expect("a fresh case");
        assert_eq!(id, LoadCaseId::new(1));
        assert!(model.load_cases()[0].self_weight);
    }

    /// A generated two-storey frame with supports and one nodal load.
    #[test]
    fn a_generated_frame_is_solvable_after_the_three_commands() {
        let mut model = Model::new();
        apply_material(&mut model, &steel()).expect("a fresh material");
        apply_section(&mut model, &ipe()).expect("the material is there");
        apply_case(&mut model, &CaseCommand::new(3, "LC")).expect("a fresh case");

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
        let expansion = expand(&document, &mut model).expect("a valid document");
        assert_eq!(expansion.nodes, 8);
        assert_eq!(expansion.members, 4);

        // Hold the ground, load a first-floor head.
        model
            .add_support_definition(SupportDefinition::new(
                SupportDefinitionId::new(10),
                "FIXED",
                Restraints::fixed(),
            ))
            .expect("a fresh definition");
        let ground: Vec<NodeId> = model
            .nodes()
            .iter()
            .filter(|node| node.z == 0.0)
            .map(|node| node.id)
            .collect();
        assert_eq!(ground.len(), 4);
        for node in &ground {
            model
                .add_support(Support::new(*node, SupportDefinitionId::new(10)))
                .expect("a fresh support");
        }
        let head = model
            .nodes()
            .iter()
            .find(|node| node.z > 0.0)
            .map(|node| node.id)
            .expect("a first-floor node");
        model
            .add_load(Load::Nodal {
                case: LoadCaseId::new(3),
                load: NodalLoad::new(head, [1.0, 0.0, -2.0], [0.0; 3]),
            })
            .expect("a fresh load");
        model
            .add_combination(Combination::new(
                CombinationId::new(4),
                "ULS",
                vec![(LoadCaseId::new(3), 1.0)],
            ))
            .expect("a fresh combination");
        model.apply_supports().expect("valid supports");

        let mut set = ElementSet::build(&model).expect("a generated frame is a valid model");
        set.apply_supports(&model);
        let plan = crate::analysis::LoadPlan::build(&model, CombinationId::new(4))
            .expect("a valid combination");
        let load = plan
            .right_hand_side(&model, &set)
            .expect("the load reaches the equations");
        let displacement =
            solve(&set, assemble_stiffness(&set), &load).expect("a generated frame solves");
        assert!(displacement.iter().any(|value| value.abs() > 0.0));
    }

    /// The generated members carry the section the command created.
    #[test]
    fn generated_members_use_the_commanded_section() {
        let mut model = Model::new();
        apply_material(&mut model, &steel()).expect("a fresh material");
        apply_section(&mut model, &ipe()).expect("the material is there");

        let mut document = ModelingDocument::new();
        document
            .grids
            .push(Grid::new(1, "primary", vec![0.0], vec![0.0], vec![0.0]));
        document.stories.push(Story::new(1, "ground", 0.0));
        document.stories.push(Story::new(2, "first", 3.0));
        document.frames.push(FrameGenerator::new(
            1,
            "column",
            1,
            1,
            2,
            2,
            ElementKind::Frame,
        ));
        expand(&document, &mut model).expect("a valid document");

        let member: &Member = &model.members()[0];
        assert_eq!(member.section, SectionId::new(2));
        assert_eq!(member.kind, ElementKind::Frame);
    }
}
