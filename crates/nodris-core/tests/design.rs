//! The design contract, tested from outside the crate.
//!
//! The most dangerous design-check bug is not a wrong number: it is a correct
//! number with the wrong claim attached. These tests pin the claims rather than
//! the arithmetic — that every check names its clause, that an indicative
//! report cannot pass itself off as compliance, and that a buckling factor is
//! never presented as a check that passed.

use nodris_core::design::{
    bending_check, buckling_factor, compression_check, flexural_buckling_check, interaction_checks,
    ltb_design_check, shear_check, CheckStatus, DesignBasis, DesignCheck, DesignReport,
};
use nodris_core::steel::{
    Axis, BucklingCurve, FlexuralCheck, InteractionCheck, LtbCheck, PartialFactors,
};

fn flexural() -> FlexuralCheck {
    FlexuralCheck {
        axis: Axis::Y,
        n_cr: 10_824.0,
        slenderness: 0.4201,
        alpha: BucklingCurve::B.alpha(),
        phi: 0.6256,
        chi: 0.9177,
        n_b_rd: 1753.0,
    }
}

fn lateral() -> LtbCheck {
    LtbCheck {
        m_cr: 87.45,
        slenderness: 1.563,
        alpha: BucklingCurve::B.alpha(),
        phi: 1.9195,
        chi: 0.3297,
        m_b_rd: 70.5,
    }
}

fn interaction() -> InteractionCheck {
    InteractionCheck {
        utilisation_y: 0.666,
        utilisation_z: 0.829,
        k_yy: 1.0183,
        k_zy: 0.8146,
        governing: Axis::Z,
    }
}

/// Every check the steel module can produce.
fn steel_checks() -> Vec<DesignCheck> {
    let factors = PartialFactors::default();
    let mut checks = vec![
        compression_check(500.0, 1909.9, factors),
        bending_check(80.0, 213.74, factors),
        shear_check(100.0, 526.1, factors),
        flexural_buckling_check(500.0, &flexural()),
        // Below the lateral-torsional resistance of 70.5, so the set passes.
        ltb_design_check(60.0, &lateral()),
    ];
    checks.extend(interaction_checks(&interaction()));
    checks
}

#[test]
fn every_steel_check_carries_a_clause() {
    for check in steel_checks() {
        assert!(!check.clause().is_empty(), "{} has no clause", check.name());
        assert!(!check.name().is_empty());
        assert!(check.utilisation().is_finite(), "{:?}", check);
        assert_ne!(check.status(), CheckStatus::NotChecked, "{:?}", check);
    }
}

#[test]
fn every_steel_check_names_the_standard_it_follows() {
    for check in steel_checks() {
        assert!(
            check.clause().starts_with("EN 1993-1-1"),
            "{} cites {}",
            check.name(),
            check.clause()
        );
    }
}

#[test]
fn a_buckling_factor_is_never_a_code_compliance_check() {
    let factor = buckling_factor(12.03, "combination 5");
    assert_eq!(factor.status(), CheckStatus::NotChecked);
    assert!(factor.clause().is_empty());
    assert!(factor.name().contains("not a code check"));

    // Even inside a compliance report it stays what it is: it cannot become
    // the governing utilisation, and it cannot make the report pass.
    let mut report = DesignReport::new(DesignBasis::CodeCompliance, "EN 1993-1-1");
    report.push(factor);
    assert!(report.worst().is_none());
    assert!(!report.passes());
}

#[test]
fn a_buckling_factor_cannot_outrank_a_real_check() {
    let mut report = DesignReport::new(DesignBasis::CodeCompliance, "EN 1993-1-1");
    report.push(compression_check(500.0, 1909.9, PartialFactors::default()));
    // A factor of 40 is a large number and a low utilisation; it must not be
    // read as the governing check either way.
    report.push(buckling_factor(40.0, "combination 5"));

    let worst = report.worst().expect("one real check");
    assert_eq!(worst.name(), "compression");
}

#[test]
fn the_governing_utilisation_is_not_a_compliance_statement() {
    // A report can have every check below one and still not be a code check,
    // because it was made on the indicative basis.
    let mut report = DesignReport::new(DesignBasis::Indicative, "none");
    for check in steel_checks() {
        report.push(check);
    }
    assert!(report.passes());
    assert!(!report.basis().is_compliance());

    // The same checks on the compliance basis are a compliance statement.
    let mut compliant = DesignReport::new(DesignBasis::CodeCompliance, "EN 1993-1-1");
    for check in steel_checks() {
        compliant.push(check);
    }
    assert!(compliant.passes());
    assert!(compliant.basis().is_compliance());
}

#[test]
fn a_failing_check_fails_the_report() {
    let mut report = DesignReport::new(DesignBasis::CodeCompliance, "EN 1993-1-1");
    report.push(compression_check(500.0, 1909.9, PartialFactors::default()));
    assert!(report.passes());

    // Twice the plastic moment.
    report.push(bending_check(430.0, 213.74, PartialFactors::default()));
    assert!(!report.passes());
    assert_eq!(report.worst().unwrap().status(), CheckStatus::Fail);
}

#[test]
fn assumptions_travel_with_the_numbers_they_justify() {
    let report = DesignReport::new(DesignBasis::CodeCompliance, "EN 1993-1-1")
        .with_assumption("buckling curve B from Table 6.2, hot-rolled I section")
        .with_assumption("no lateral restraint between floor levels")
        .with_assumption("Cm from a parabolic moment diagram");

    assert_eq!(report.assumptions().len(), 3);
    assert!(report.assumptions()[0].contains("curve B"));
    assert_eq!(report.standard(), "EN 1993-1-1");
}

#[test]
fn a_check_without_a_clause_says_so_rather_than_borrowing_one() {
    let check = DesignCheck::not_checked("progressive collapse", "out of scope for this build");
    assert!(check.clause().is_empty());
    assert_eq!(check.status(), CheckStatus::NotChecked);
    assert!(check.utilisation().is_nan());
    assert_eq!(check.note(), Some("out of scope for this build"));
}

#[test]
fn the_interaction_pair_reports_both_expressions() {
    let checks = interaction_checks(&interaction());
    assert_eq!(checks.len(), 2);
    assert!(checks[0].clause().contains("6.61"));
    assert!(checks[1].clause().contains("6.62"));
    // The weak axis governs in this example, so its expression is the larger.
    assert!(checks[1].utilisation() > checks[0].utilisation());
}
