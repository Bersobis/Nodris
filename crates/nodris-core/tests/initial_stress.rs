//! The geometric stiffness must not resist a rigid translation.
//!
//! A translation changes no internal force, so `Kg·d` has to vanish for a
//! uniform `d` on every formulation. A buckling factor can come out right while
//! this is wrong — the factor samples one mode — and the error would then show
//! up as a spurious force the first time a second-order path leaned on it.
//!
//! A rigid *rotation* is a different matter, and this kernel does not claim it.
//! The frame carries the consistent axial matrix and the shell and patch
//! integrate transverse slopes against the membrane resultants; both are
//! linearised about the reference state, so a rigid tilt of that state does
//! produce a force. That is a limit of the formulation, not a defect in the
//! assembly, and it is recorded in
//! `docs/NUMERICAL-KERNEL-ELEMENT-INTENT.md` rather than asserted here as an
//! invariant the code does not have.
//!
//! The sign test is the other half: tension has to stiffen and compression has
//! to soften, on the same mode.

use nodris_core::{
    BSplinePatch, Element, FrameElement, IgaPatchElement, InitialStress, Material, MaterialId,
    Section, SectionId, ShellElement, Vec3, DOF_PER_NODE,
};

fn material() -> Material {
    Material::from_mpa(MaterialId::new(1), "S355", 7850.0, 210_000.0, 0.3)
}

fn section() -> Section {
    Section::new(
        SectionId::new(2),
        "IPE 300",
        MaterialId::new(1),
        5.38e-3,
        8.356e-5,
        6.04e-6,
        2.01e-7,
        1.0e-7,
    )
}

/// A rigid translation of every node, in global components.
fn translation(positions: &[Vec3], shift: Vec3) -> Vec<f64> {
    let mut field = Vec::with_capacity(positions.len() * DOF_PER_NODE);
    for _ in positions {
        field.extend([shift.x, shift.y, shift.z, 0.0, 0.0, 0.0]);
    }
    field
}

/// `Kg · d` for a row-major square matrix.
fn product(matrix: &[f64], field: &[f64]) -> Vec<f64> {
    let size = field.len();
    (0..size)
        .map(|row| {
            (0..size)
                .map(|column| matrix[row * size + column] * field[column])
                .sum()
        })
        .collect()
}

/// Largest force a rigid motion produced, relative to the size of the terms
/// that could have produced it.
fn relative_residual(matrix: &[f64], field: &[f64]) -> f64 {
    let forces = product(matrix, field);
    let largest_force = forces
        .iter()
        .fold(0.0_f64, |peak, value| peak.max(value.abs()));
    let largest_matrix = matrix
        .iter()
        .fold(0.0_f64, |peak, value| peak.max(value.abs()));
    let largest_field = field
        .iter()
        .fold(0.0_f64, |peak, value| peak.max(value.abs()));
    let scale = largest_matrix * largest_field;
    if scale > 0.0 {
        largest_force / scale
    } else {
        largest_force
    }
}

/// `dᵀ·Kg·d` for a mode `d`.
fn quadratic_form(matrix: &[f64], field: &[f64]) -> f64 {
    product(matrix, field)
        .iter()
        .zip(field)
        .map(|(force, displacement)| force * displacement)
        .sum()
}

fn frame() -> (FrameElement, Vec<Vec3>) {
    let start = Vec3::ZERO;
    let end = Vec3::new(2.0, 0.0, 0.0);
    let element = FrameElement::new(start, end, 0.0, &material(), &section(), 0, 6)
        .expect("a two-metre frame");
    (element, vec![start, end])
}

fn shell() -> (ShellElement, Vec<Vec3>) {
    let corners = [
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(2.0, 2.0, 0.0),
        Vec3::new(0.0, 2.0, 0.0),
    ];
    let element =
        ShellElement::new(corners, 0.02, &material(), [0, 1, 2, 3]).expect("a flat shell");
    (element, corners.to_vec())
}

fn patch() -> (IgaPatchElement, Vec<Vec3>) {
    let grid = vec![
        vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 2.0, 0.0)],
        vec![Vec3::new(2.0, 0.0, 0.0), Vec3::new(2.0, 2.0, 0.0)],
    ];
    let geometry = BSplinePatch::from_grid(&grid, 1, 1).expect("a 2 by 2 net");
    let element = IgaPatchElement::new(geometry, 0.02, &material(), &[0, 1, 2, 3])
        .expect("a valid patch element");
    let positions = grid.into_iter().flatten().collect();
    (element, positions)
}

/// Runs the rigid-translation checks on one formulation.
fn check_translation_invariance(element: &dyn Element, positions: &[Vec3], stress: InitialStress) {
    let matrix = element
        .geometric_stiffness(stress)
        .expect("this formulation has a geometric stiffness");
    assert_eq!(
        matrix.len(),
        positions.len().pow(2) * DOF_PER_NODE * DOF_PER_NODE
    );

    let shifts = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    for shift in shifts {
        let field = translation(positions, shift);
        let residual = relative_residual(&matrix, &field);
        assert!(
            residual < 1.0e-12,
            "translation {shift:?} produced {residual:e} of the force"
        );
    }
}

/// A transverse displacement of one free node, for the sign check.
fn bending_mode(positions: usize, node: usize, component: usize) -> Vec<f64> {
    let mut field = vec![0.0; positions * DOF_PER_NODE];
    field[node * DOF_PER_NODE + component] = 1.0;
    field
}

#[test]
fn a_frame_ignores_a_rigid_translation() {
    let (element, positions) = frame();
    check_translation_invariance(&element, &positions, InitialStress::axial(100.0));
    check_translation_invariance(&element, &positions, InitialStress::axial(-100.0));
}

#[test]
fn a_shell_ignores_a_rigid_translation() {
    let (element, positions) = shell();
    check_translation_invariance(
        &element,
        &positions,
        InitialStress::membrane(50.0, 20.0, 5.0),
    );
    check_translation_invariance(
        &element,
        &positions,
        InitialStress::membrane(-50.0, -20.0, -5.0),
    );
}

#[test]
fn a_patch_ignores_a_rigid_translation() {
    let (element, positions) = patch();
    check_translation_invariance(
        &element,
        &positions,
        InitialStress::membrane(50.0, 20.0, 5.0),
    );
    check_translation_invariance(
        &element,
        &positions,
        InitialStress::membrane(-50.0, -20.0, -5.0),
    );
}

#[test]
fn tension_and_compression_pull_the_same_mode_in_opposite_directions() {
    let (element, positions) = frame();
    let mode = bending_mode(positions.len(), 1, 2);

    let tension = element
        .geometric_stiffness(InitialStress::axial(100.0))
        .expect("a frame has a geometric stiffness");
    let compression = element
        .geometric_stiffness(InitialStress::axial(-100.0))
        .expect("a frame has a geometric stiffness");

    let stiffening = quadratic_form(&tension, &mode);
    let softening = quadratic_form(&compression, &mode);
    assert!(stiffening > 0.0, "{stiffening:e}");
    assert!(softening < 0.0, "{softening:e}");
    assert!(
        (stiffening + softening).abs() < 1.0e-9 * stiffening.abs(),
        "{stiffening:e} against {softening:e}"
    );
}

#[test]
fn a_shells_membrane_state_stiffens_a_transverse_mode() {
    let (element, positions) = shell();
    let mode = bending_mode(positions.len(), 1, 2);

    let tension = element
        .geometric_stiffness(InitialStress::membrane(50.0, 20.0, 5.0))
        .expect("a shell has a geometric stiffness");
    let compression = element
        .geometric_stiffness(InitialStress::membrane(-50.0, -20.0, -5.0))
        .expect("a shell has a geometric stiffness");

    let stiffening = quadratic_form(&tension, &mode);
    let softening = quadratic_form(&compression, &mode);
    assert!(stiffening > 0.0, "{stiffening:e}");
    assert!(softening < 0.0, "{softening:e}");
}
