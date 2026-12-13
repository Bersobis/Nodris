//! Why the solver treated a member or a node the way it did.
//!
//! A formulation can be weaker than the model implies. A truss carries no
//! bending; a section with no torsional constant cannot carry torque. Both are
//! legal models and both produce plausible numbers, so the analysis reports the
//! treatment it actually used instead of leaving the reader to infer it.
//!
//! Model diagnostics and solver warnings are separate classes. The first says
//! something about the model the user wrote; the second says something about
//! the run, such as how many degrees of freedom were removed because nothing
//! resisted them. Mixing them is how a warning about a truss ends up looking
//! like a solver problem.

use crate::analysis::SolveStats;
use crate::model::{ElementKind, Model, ObjectKind, ObjectRef};

/// How much attention a diagnostic deserves.
///
/// There is no blocking level: a model that cannot be analysed stops with an
/// error. A diagnostic is what remains when the analysis does run and the
/// reader should know how.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DiagnosticSeverity {
    /// A decision the user might not have intended, but which is consistent.
    Info,
    /// A decision that probably does not match the user's intent.
    Warning,
}

impl DiagnosticSeverity {
    /// Stable spelling used by reports and the command line.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Info => "info",
            Self::Warning => "warning",
        }
    }
}

/// Which side of the analysis a diagnostic describes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DiagnosticClass {
    /// A property of the model the user wrote.
    Model,
    /// A property of the run the solver performed.
    Solver,
}

impl DiagnosticClass {
    /// The name shown next to the message.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Model => "model",
            Self::Solver => "solver",
        }
    }
}

/// One decision made while preparing or solving a model.
#[derive(Clone, Debug, PartialEq)]
pub struct Diagnostic {
    class: DiagnosticClass,
    severity: DiagnosticSeverity,
    object: Option<ObjectRef>,
    message: String,
    remediation: Option<String>,
}

impl Diagnostic {
    /// A note about the model.
    pub fn model(severity: DiagnosticSeverity, message: impl Into<String>) -> Self {
        Self {
            class: DiagnosticClass::Model,
            severity,
            object: None,
            message: message.into(),
            remediation: None,
        }
    }

    /// A note about the run.
    pub fn solver(severity: DiagnosticSeverity, message: impl Into<String>) -> Self {
        Self {
            class: DiagnosticClass::Solver,
            severity,
            object: None,
            message: message.into(),
            remediation: None,
        }
    }

    /// Names the single object the decision is about.
    pub fn about(mut self, object: ObjectRef) -> Self {
        self.object = Some(object);
        self
    }

    /// Says what to change if the decision was not what the user wanted.
    pub fn with_remediation(mut self, remediation: impl Into<String>) -> Self {
        self.remediation = Some(remediation.into());
        self
    }

    /// Which side of the analysis this describes.
    pub fn class(&self) -> DiagnosticClass {
        self.class
    }

    /// How much attention it deserves.
    pub fn severity(&self) -> DiagnosticSeverity {
        self.severity
    }

    /// The object it is about, when there is a single one.
    pub fn object(&self) -> Option<ObjectRef> {
        self.object
    }

    /// The message, without the class or the remediation.
    pub fn message(&self) -> &str {
        &self.message
    }

    /// What to change, when there is a suggestion.
    pub fn remediation(&self) -> Option<&str> {
        self.remediation.as_deref()
    }

    /// One line, in the form a log panel or a command line prints.
    pub fn render(&self) -> String {
        let mut line = format!("{}: {}: ", self.class.as_str(), self.severity.as_str());
        if let Some(object) = self.object {
            line.push_str(&format!(
                "{} {}: ",
                object.kind.as_str(),
                object.id.unwrap_or(0)
            ));
        }
        line.push_str(&self.message);
        if let Some(remediation) = &self.remediation {
            line.push_str(&format!(" (fix: {remediation})"));
        }
        line
    }
}

/// How many ids a message lists before it stops counting them out.
const MAX_LISTED: usize = 8;

fn id_list(ids: &[u32]) -> String {
    let mut listed: Vec<String> = ids.iter().take(MAX_LISTED).map(u32::to_string).collect();
    if ids.len() > MAX_LISTED {
        listed.push(format!("and {} more", ids.len() - MAX_LISTED));
    }
    listed.join(", ")
}

/// Everything worth saying about a model and the run that solved it.
///
/// Model diagnostics describe the model as written; solver warnings describe
/// what the solve had to do. Both are returned together so a report can show
/// one list, but the class keeps them apart.
pub fn classify(model: &Model, stats: &SolveStats) -> Vec<Diagnostic> {
    let mut out = Vec::new();

    let trusses: Vec<u32> = model
        .members()
        .iter()
        .filter(|member| member.kind == ElementKind::Truss)
        .map(|member| member.id.get())
        .collect();
    if !trusses.is_empty() {
        out.push(
            Diagnostic::model(
                DiagnosticSeverity::Info,
                format!(
                    "truss member(s) {} carry no bending or torsion",
                    id_list(&trusses)
                ),
            )
            .with_remediation("use the frame formulation where the connection transmits moment"),
        );
    }

    for section in model.sections() {
        if section.torsion_constant > 0.0 {
            continue;
        }
        let users: Vec<u32> = model
            .members()
            .iter()
            .filter(|member| member.section == section.id)
            .map(|member| member.id.get())
            .collect();
        if users.is_empty() {
            continue;
        }
        out.push(
            Diagnostic::model(
                DiagnosticSeverity::Warning,
                format!(
                    "section {} has no torsion constant; member(s) {} cannot carry torque",
                    section.id.get(),
                    id_list(&users)
                ),
            )
            .about(ObjectRef::new(ObjectKind::Section, section.id.get()))
            .with_remediation(
                "give the section a torsion constant, or remove the torsional load path",
            ),
        );
    }

    if stats.deactivated() > 0 {
        out.push(
            Diagnostic::solver(
                DiagnosticSeverity::Info,
                format!(
                    "{} degree(s) of freedom carried no stiffness and were removed from the solve",
                    stats.deactivated()
                ),
            )
            .with_remediation(
                "this is expected for truss rotations and shell drilling; check any other node",
            ),
        );
    }
    if stats.parts() > 1 {
        out.push(
            Diagnostic::solver(
                DiagnosticSeverity::Info,
                format!(
                    "the system has {} connected parts with no coupling between them",
                    stats.parts()
                ),
            )
            .with_remediation(
                "this is expected for separate buildings in one file; check any part that should be tied",
            ),
        );
    }
    if stats.tied() > 0 {
        out.push(Diagnostic::solver(
            DiagnosticSeverity::Info,
            format!(
                "{} degree(s) of freedom follow a tie instead of an equation",
                stats.tied()
            ),
        ));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Material, MaterialId, Member, MemberId, Node, NodeId, Section, SectionId};

    fn material() -> Material {
        Material::from_mpa(MaterialId::new(1), "S355", 7850.0, 210_000.0, 0.3)
    }

    fn section(torsion: f64) -> Section {
        Section::new(
            SectionId::new(2),
            "IPE 300",
            MaterialId::new(1),
            5.38e-3,
            8.356e-5,
            6.04e-6,
            torsion,
            1.0e-7,
        )
    }

    fn bar(kind: ElementKind, torsion: f64) -> Model {
        let mut model = Model::new();
        model.add_material(material()).unwrap();
        model.add_section(section(torsion)).unwrap();
        model
            .add_node(Node::new(NodeId::new(1), 0.0, 0.0, 0.0))
            .unwrap();
        model
            .add_node(Node::new(NodeId::new(2), 2.0, 0.0, 0.0))
            .unwrap();
        model
            .add_member(Member::new(
                MemberId::new(3),
                NodeId::new(1),
                NodeId::new(2),
                SectionId::new(2),
                0.0,
                kind,
            ))
            .unwrap();
        model
    }

    #[test]
    fn a_truss_is_reported_as_carrying_no_bending() {
        let model = bar(ElementKind::Truss, 1.0e-7);
        let diagnostics = classify(&model, &SolveStats::default());
        assert_eq!(diagnostics.len(), 1);
        let diagnostic = &diagnostics[0];
        assert_eq!(diagnostic.class(), DiagnosticClass::Model);
        assert_eq!(diagnostic.severity(), DiagnosticSeverity::Info);
        assert!(diagnostic.message().contains("carry no bending"));
        assert!(diagnostic.remediation().is_some());
        assert!(diagnostic.render().starts_with("model: info:"));
    }

    #[test]
    fn a_section_without_torsion_is_a_warning_about_that_section() {
        let model = bar(ElementKind::Frame, 0.0);
        let diagnostics = classify(&model, &SolveStats::default());
        assert_eq!(diagnostics.len(), 1);
        let diagnostic = &diagnostics[0];
        assert_eq!(diagnostic.severity(), DiagnosticSeverity::Warning);
        assert_eq!(
            diagnostic.object(),
            Some(ObjectRef::new(ObjectKind::Section, 2))
        );
        assert!(diagnostic.message().contains("cannot carry torque"));
    }

    #[test]
    fn a_frame_with_torsion_is_quiet() {
        let model = bar(ElementKind::Frame, 1.0e-7);
        assert!(classify(&model, &SolveStats::default()).is_empty());
    }
}
