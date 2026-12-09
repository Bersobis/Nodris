//! The design-check contract: what a check is, and what it may claim.
//!
//! A number with a standard's clause next to it looks authoritative. That is
//! the whole danger: an elastic eigenvalue, an indicative ratio and a clause
//! check all print the same way unless the result says which it is. This module
//! says so — every report carries its basis, every check carries its clause or
//! the absence of one, and a value that is not a code check says "not a code
//! check" in its name rather than leaving the reader to infer it.
//!
//! The contract comes before the first standard on purpose. If the standards
//! came first, each would shape the API around itself, and the distinction
//! between indicative and compliant would be discovered late.

use crate::math::Real;
use crate::steel::{FlexuralCheck, InteractionCheck, LtbCheck, PartialFactors};

/// What a report's numbers are entitled to be used for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DesignBasis {
    /// A ratio computed to show scale, not compliance. Nothing here may be
    /// presented as a code check.
    Indicative,
    /// Checks against a named standard, with its clauses and partial factors.
    CodeCompliance,
}

impl DesignBasis {
    /// The name used in a report.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Indicative => "indicative",
            Self::CodeCompliance => "code compliance",
        }
    }

    /// True when the numbers may be presented as a compliance statement.
    pub fn is_compliance(self) -> bool {
        self == Self::CodeCompliance
    }
}

/// How a check came out.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CheckStatus {
    /// The utilisation is at or below one.
    Pass,
    /// The utilisation is above one.
    Fail,
    /// The check could not be made, or was never a code check to begin with.
    NotChecked,
}

impl CheckStatus {
    /// The name used in a report.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Pass => "pass",
            Self::Fail => "fail",
            Self::NotChecked => "not checked",
        }
    }
}

/// One check: what was compared, against which clause, and how it came out.
#[derive(Clone, Debug, PartialEq)]
pub struct DesignCheck {
    /// The clause the check follows, or an empty string when it follows none.
    clause: &'static str,
    /// What was checked, in words a reader can match to the clause.
    name: String,
    /// Demand over resistance.
    utilisation: Real,
    /// The outcome.
    status: CheckStatus,
    /// Anything the reader needs to interpret the number.
    note: Option<String>,
}

impl DesignCheck {
    /// A clause check, passing or failing on its utilisation.
    pub fn new(clause: &'static str, name: impl Into<String>, utilisation: Real) -> Self {
        let status = if utilisation <= 1.0 {
            CheckStatus::Pass
        } else {
            CheckStatus::Fail
        };
        Self {
            clause,
            name: name.into(),
            utilisation,
            status,
            note: None,
        }
    }

    /// A check that was not made, with the reason.
    pub fn not_checked(name: impl Into<String>, reason: impl Into<String>) -> Self {
        Self {
            clause: "",
            name: name.into(),
            utilisation: Real::NAN,
            status: CheckStatus::NotChecked,
            note: Some(reason.into()),
        }
    }

    /// Adds a note to the check.
    pub fn with_note(mut self, note: impl Into<String>) -> Self {
        self.note = Some(note.into());
        self
    }

    /// The clause, or an empty string when the check follows none.
    pub fn clause(&self) -> &'static str {
        self.clause
    }

    /// What was checked.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Demand over resistance.
    pub fn utilisation(&self) -> Real {
        self.utilisation
    }

    /// The outcome.
    pub fn status(&self) -> CheckStatus {
        self.status
    }

    /// Anything the reader needs to interpret the number.
    pub fn note(&self) -> Option<&str> {
        self.note.as_deref()
    }
}

/// The checks of one member, with what they are entitled to claim.
#[derive(Clone, Debug)]
pub struct DesignReport {
    basis: DesignBasis,
    standard: &'static str,
    assumptions: Vec<String>,
    checks: Vec<DesignCheck>,
}

impl DesignReport {
    /// An empty report on a basis and a standard.
    pub fn new(basis: DesignBasis, standard: &'static str) -> Self {
        Self {
            basis,
            standard,
            assumptions: Vec::new(),
            checks: Vec::new(),
        }
    }

    /// Records an assumption the numbers depend on.
    pub fn with_assumption(mut self, assumption: impl Into<String>) -> Self {
        self.assumptions.push(assumption.into());
        self
    }

    /// Adds a check.
    pub fn push(&mut self, check: DesignCheck) {
        self.checks.push(check);
    }

    /// What the report is entitled to be used for.
    pub fn basis(&self) -> DesignBasis {
        self.basis
    }

    /// The standard the clauses come from.
    pub fn standard(&self) -> &'static str {
        self.standard
    }

    /// The assumptions the numbers rest on.
    pub fn assumptions(&self) -> &[String] {
        &self.assumptions
    }

    /// The checks, in the order they were added.
    pub fn checks(&self) -> &[DesignCheck] {
        &self.checks
    }

    /// The check with the largest utilisation, ignoring those not made.
    pub fn worst(&self) -> Option<&DesignCheck> {
        self.checks
            .iter()
            .filter(|check| check.status != CheckStatus::NotChecked)
            .max_by(|left, right| {
                left.utilisation
                    .partial_cmp(&right.utilisation)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
    }

    /// True when every check that was made passed.
    ///
    /// A report that made no check at all does not pass: an empty set of
    /// satisfied checks is not evidence of anything.
    pub fn passes(&self) -> bool {
        let made: Vec<&DesignCheck> = self
            .checks
            .iter()
            .filter(|check| check.status != CheckStatus::NotChecked)
            .collect();
        !made.is_empty() && made.iter().all(|check| check.status == CheckStatus::Pass)
    }
}

/// The compression check of 6.2.4.
pub fn compression_check(n_ed: Real, resistance: Real, factors: PartialFactors) -> DesignCheck {
    DesignCheck::new(
        "EN 1993-1-1 6.2.4",
        "compression",
        n_ed / (resistance / factors.gamma_m0),
    )
}

/// The bending check of 6.2.5.
pub fn bending_check(m_ed: Real, resistance: Real, factors: PartialFactors) -> DesignCheck {
    DesignCheck::new(
        "EN 1993-1-1 6.2.5",
        "bending",
        m_ed / (resistance / factors.gamma_m0),
    )
}

/// The shear check of 6.2.6.
pub fn shear_check(v_ed: Real, resistance: Real, factors: PartialFactors) -> DesignCheck {
    DesignCheck::new(
        "EN 1993-1-1 6.2.6",
        "shear",
        v_ed / (resistance / factors.gamma_m0),
    )
}

/// The flexural buckling check of 6.3.1.
pub fn flexural_buckling_check(n_ed: Real, check: &FlexuralCheck) -> DesignCheck {
    DesignCheck::new(
        "EN 1993-1-1 6.3.1",
        format!("flexural buckling about {}", check.axis.as_str()),
        n_ed / check.n_b_rd,
    )
    .with_note(format!(
        "chi = {:.4}, slenderness = {:.4}",
        check.chi, check.slenderness
    ))
}

/// The lateral-torsional check of 6.3.2.
pub fn ltb_design_check(m_ed: Real, check: &LtbCheck) -> DesignCheck {
    DesignCheck::new(
        "EN 1993-1-1 6.3.2",
        "lateral-torsional buckling",
        m_ed / check.m_b_rd,
    )
    .with_note(format!(
        "chi_LT = {:.4}, slenderness = {:.4}",
        check.chi, check.slenderness
    ))
}

/// Both expressions of the 6.3.3 interaction.
pub fn interaction_checks(check: &InteractionCheck) -> [DesignCheck; 2] {
    [
        DesignCheck::new(
            "EN 1993-1-1 6.3.3 (6.61)",
            "axial plus bending about y",
            check.utilisation_y,
        ),
        DesignCheck::new(
            "EN 1993-1-1 6.3.3 (6.62)",
            "axial plus bending about z",
            check.utilisation_z,
        ),
    ]
}

/// An elastic buckling factor, as what it is: an indicative value.
///
/// The factor is the multiple of a reference load at which the elastic
/// stiffness becomes singular. It is not a utilisation, and presenting it as
/// one would be a category error, so it is reported with no clause and the
/// status that says no check was made.
pub fn buckling_factor(factor: Real, reference: &str) -> DesignCheck {
    DesignCheck::not_checked(
        "linear buckling factor - not a code check",
        format!("an elastic eigenvalue against {reference}, not a resistance ratio"),
    )
    .with_utilisation(factor)
}

impl DesignCheck {
    /// Replaces the utilisation, for a value that is not a ratio.
    fn with_utilisation(mut self, utilisation: Real) -> Self {
        self.utilisation = utilisation;
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::steel::{Axis, BucklingCurve};

    #[test]
    fn a_utilisation_decides_the_status() {
        assert_eq!(
            DesignCheck::new("clause", "check", 0.9).status(),
            CheckStatus::Pass
        );
        assert_eq!(
            DesignCheck::new("clause", "check", 1.0).status(),
            CheckStatus::Pass
        );
        assert_eq!(
            DesignCheck::new("clause", "check", 1.01).status(),
            CheckStatus::Fail
        );
    }

    #[test]
    fn an_indicative_report_is_not_a_compliance_statement() {
        let mut report = DesignReport::new(DesignBasis::Indicative, "EN 1993-1-1");
        report.push(DesignCheck::new("", "ratio", 0.5));

        assert!(!report.basis().is_compliance());
        assert_eq!(report.basis().as_str(), "indicative");
        // It can still say every check it made passed; what it cannot say is
        // that it is a code check.
        assert!(report.passes());
        assert_eq!(DesignBasis::CodeCompliance.as_str(), "code compliance");
        assert!(DesignBasis::CodeCompliance.is_compliance());
    }

    #[test]
    fn the_worst_check_ignores_the_ones_not_made() {
        let mut report = DesignReport::new(DesignBasis::CodeCompliance, "EN 1993-1-1");
        report.push(DesignCheck::new("a", "small", 0.4));
        report.push(DesignCheck::new("b", "large", 0.9));
        report.push(buckling_factor(3.5, "combination 2"));

        let worst = report.worst().expect("two checks were made");
        assert_eq!(worst.name(), "large");
        assert_eq!(worst.utilisation(), 0.9);
    }

    #[test]
    fn a_report_with_no_checks_does_not_pass() {
        let report = DesignReport::new(DesignBasis::CodeCompliance, "EN 1993-1-1");
        assert!(!report.passes());
        assert!(report.worst().is_none());
    }

    #[test]
    fn a_buckling_factor_says_it_is_not_a_code_check() {
        let check = buckling_factor(3.5, "combination 2");
        assert_eq!(check.status(), CheckStatus::NotChecked);
        assert!(check.name().contains("not a code check"));
        assert!(check.clause().is_empty());
        assert_eq!(check.utilisation(), 3.5);
        assert!(check.note().unwrap().contains("elastic eigenvalue"));
    }

    #[test]
    fn assumptions_travel_with_the_report() {
        let report = DesignReport::new(DesignBasis::CodeCompliance, "EN 1993-1-1")
            .with_assumption("hot-rolled section")
            .with_assumption("no lateral restraint between floors");
        assert_eq!(report.assumptions().len(), 2);
        assert_eq!(report.standard(), "EN 1993-1-1");
    }

    #[test]
    fn the_steel_results_become_clause_bearing_checks() {
        let buckling = FlexuralCheck {
            axis: Axis::Y,
            n_cr: 10_824.0,
            slenderness: 0.4201,
            alpha: BucklingCurve::B.alpha(),
            phi: 0.6256,
            chi: 0.9177,
            n_b_rd: 1753.0,
        };
        let check = flexural_buckling_check(500.0, &buckling);
        assert_eq!(check.clause(), "EN 1993-1-1 6.3.1");
        assert_eq!(check.status(), CheckStatus::Pass);
        assert!((check.utilisation() - 500.0 / 1753.0).abs() < 1.0e-12);
        assert!(check.note().unwrap().contains("chi = 0.9177"));
    }

    #[test]
    fn the_interaction_produces_both_expressions() {
        let interaction = InteractionCheck {
            utilisation_y: 0.666,
            utilisation_z: 1.2,
            k_yy: 1.018,
            k_zy: 0.815,
            governing: Axis::Z,
        };
        let checks = interaction_checks(&interaction);
        assert_eq!(checks[0].clause(), "EN 1993-1-1 6.3.3 (6.61)");
        assert_eq!(checks[1].clause(), "EN 1993-1-1 6.3.3 (6.62)");
        assert_eq!(checks[0].status(), CheckStatus::Pass);
        assert_eq!(checks[1].status(), CheckStatus::Fail);
    }
}
