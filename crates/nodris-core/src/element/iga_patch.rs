//! Isogeometric patch element, six degrees of freedom per control point.
//!
//! The patch's own spline basis supplies the membrane, bending and transverse
//! shear fields, so the geometry and the displacement use the same functions.
//! Membrane and bending are integrated with the full Gauss rule for the spline
//! degree; shear with one order less. Under-integrating only the shear term is
//! what stops a thin patch from locking without introducing an assumed shear
//! field.
//!
//! The patch is treated as flat: control points are projected onto the plane
//! through the patch centre spanned by the parametric tangents. A mildly
//! curved patch therefore behaves as its flat projection, the same
//! approximation the four-node shell makes for a warped quad.
//!
//! The initial-stress matrix integrates the transverse slopes against the
//! membrane resultants on the same basis, so compression softens the
//! transverse field and can produce a buckling load.
//!
//! Local DOF order at each control point is `[u, v, w, θx, θy, θz]`, the order
//! shell4 uses, so ties, loads and result post-processing can be shared. The
//! drilling rotation `θz` carries no stiffness.
//!
//! Sign conventions match shell4: membrane resultants are positive in tension,
//! bending moments are positive when they compress the positive 3 face and put
//! the negative 3 face in tension, and a positive `q.z` points along the
//! positive 3 axis.

use super::shell4::plane_stress_matrix;
use super::{Element, ElementError, InitialStress, ShellForces, DOF_PER_NODE};
use crate::math::{Mat3, Real, Vec3};
use crate::model::Material;
use crate::spline::BSplinePatch;

/// A tensor-product patch carrying membrane, bending and shear stiffness.
#[derive(Clone, Debug)]
pub struct IgaPatchElement {
    patch: BSplinePatch,
    thickness: Real,
    axes: Mat3,
    area: Real,
    k_local: Vec<Real>,
    k_global: Vec<Real>,
    /// Control-point coordinates in the element plane, centred on the patch.
    x: Vec<Real>,
    y: Vec<Real>,
    dm: [[Real; 3]; 3],
    db: [[Real; 3]; 3],
    ds: Real,
    dofs: Vec<usize>,
    mass: Vec<Real>,
}

impl IgaPatchElement {
    /// Builds a patch element from its spline patch.
    ///
    /// `node_indices` gives the model node of every control point in the
    /// patch's row-major order, the same order [`BSplinePatch::basis`]
    /// returns.
    pub fn new(
        patch: BSplinePatch,
        thickness: Real,
        material: &Material,
        node_indices: &[usize],
    ) -> Result<Self, ElementError> {
        if !(thickness.is_finite() && thickness > 0.0) {
            return Err(ElementError::InvalidThickness { value: thickness });
        }
        let modulus = material.elastic_modulus;
        if !(modulus.is_finite() && modulus > 0.0) {
            return Err(ElementError::InvalidRigidity {
                name: "E",
                value: modulus,
            });
        }
        let poisson = material.poisson_ratio;
        if !poisson.is_finite() || poisson.abs() >= 1.0 {
            return Err(ElementError::InvalidPoissonRatio { value: poisson });
        }
        if !(material.density.is_finite() && material.density >= 0.0) {
            return Err(ElementError::InvalidDensity {
                value: material.density,
            });
        }
        let n_cp = patch.n_cp();
        if node_indices.len() != n_cp {
            return Err(ElementError::NodeCount {
                expected: n_cp,
                count: node_indices.len(),
            });
        }

        let axes = patch_axes(&patch)?;
        let ((u0, u1), (v0, v1)) = patch.domain();
        let centre = patch.point(0.5 * (u0 + u1), 0.5 * (v0 + v1));
        let e1 = Vec3::from_array(axes.row(0));
        let e2 = Vec3::from_array(axes.row(1));
        let mut x = Vec::with_capacity(n_cp);
        let mut y = Vec::with_capacity(n_cp);
        for point in patch.control_net().iter().flatten() {
            let offset = *point - centre;
            x.push(offset.dot(e1));
            y.push(offset.dot(e2));
        }

        let shear_modulus = modulus / (2.0 * (1.0 + poisson));
        let dm = plane_stress_matrix(modulus * thickness, poisson);
        let db = plane_stress_matrix(modulus * thickness * thickness * thickness / 12.0, poisson);
        let ds = 5.0 / 6.0 * shear_modulus * thickness;

        let size = n_cp * DOF_PER_NODE;
        let mut k_local = vec![0.0; size * size];
        let mut area = 0.0;
        // Lumped mass share of each control point: `∫ N_A dA`. The shares sum
        // to the area because the basis partitions to one. They are equal only
        // when every basis function integrates alike, which is the case over a
        // single span but not across an interior knot.
        let mut lumped = vec![0.0; n_cp];
        let full = quadrature(
            &patch,
            patch.space_u().degree() + 1,
            patch.space_v().degree() + 1,
        );
        for &(u, v, parametric_weight) in &full {
            let mapping = mapping(&patch, &x, &y, u, v);
            if !mapping.det.is_finite() || mapping.det <= 0.0 {
                return Err(if mapping.det.is_finite() && mapping.det < 0.0 {
                    ElementError::ClockwiseOrdering
                } else {
                    ElementError::DegenerateArea
                });
            }
            let weight = parametric_weight * mapping.det;
            area += weight;
            for (control_point, &value) in mapping.value.iter().enumerate() {
                lumped[control_point] += value * weight;
            }
            add_membrane(&mut k_local, &mapping, &dm, weight, size);
            add_bending(&mut k_local, &mapping, &db, weight, size);
        }

        // One order less for shear: the transverse shear field is lower degree
        // than the bending field, and integrating it fully over-stiffens a
        // thin patch.
        let shear = quadrature(
            &patch,
            patch.space_u().degree().max(1),
            patch.space_v().degree().max(1),
        );
        for &(u, v, parametric_weight) in &shear {
            let mapping = mapping(&patch, &x, &y, u, v);
            if !mapping.det.is_finite() || mapping.det <= 0.0 {
                return Err(if mapping.det.is_finite() && mapping.det < 0.0 {
                    ElementError::ClockwiseOrdering
                } else {
                    ElementError::DegenerateArea
                });
            }
            let weight = parametric_weight * mapping.det;
            add_shear(&mut k_local, &mapping, ds, weight, size);
        }
        for &(u_start, u_end) in &patch.space_u().knot_spans() {
            for &(v_start, v_end) in &patch.space_v().knot_spans() {
                for (u, v) in [
                    (u_start, v_start),
                    (u_end, v_start),
                    (u_end, v_end),
                    (u_start, v_end),
                ] {
                    let corner = mapping(&patch, &x, &y, u, v);
                    if !corner.det.is_finite() || corner.det <= 0.0 {
                        return Err(if corner.det.is_finite() && corner.det < 0.0 {
                            ElementError::ClockwiseOrdering
                        } else {
                            ElementError::DegenerateArea
                        });
                    }
                }
            }
        }
        let scale_sq = x
            .iter()
            .zip(&y)
            .map(|(xi, yi)| xi * xi + yi * yi)
            .fold(0.0_f64, |peak, value| peak.max(value));
        if !(area.is_finite() && scale_sq.is_finite() && scale_sq > 0.0)
            || area <= 1.0e-12 * scale_sq
        {
            return Err(ElementError::DegenerateArea);
        }

        let k_global = transform_to_global(&axes, &k_local, size);

        let mut dofs = Vec::with_capacity(size);
        for &node in node_indices {
            for component in 0..DOF_PER_NODE {
                dofs.push(node * DOF_PER_NODE + component);
            }
        }

        let translational = material.density * thickness / 1000.0;
        let rotary = material.density * thickness * thickness * thickness / 12.0 / 1000.0;
        let mut mass = vec![0.0; size];
        for (control_point, &share) in lumped.iter().enumerate() {
            for component in 0..3 {
                mass[control_point * DOF_PER_NODE + component] = translational * share;
            }
            for component in 3..5 {
                mass[control_point * DOF_PER_NODE + component] = rotary * share;
            }
        }

        Ok(Self {
            patch,
            thickness,
            axes,
            area,
            k_local,
            k_global,
            x,
            y,
            dm,
            db,
            ds,
            dofs,
            mass,
        })
    }

    /// Area of the flat patch.
    pub fn area(&self) -> Real {
        self.area
    }

    /// Thickness the element was built with.
    pub fn thickness(&self) -> Real {
        self.thickness
    }

    /// The local matrix, kept for post-processing.
    pub fn local_stiffness(&self) -> &[Real] {
        &self.k_local
    }

    /// Initial-stress matrix from the membrane resultants [kN/m], tension
    /// positive.
    ///
    /// The transverse slopes are integrated against `nx`, `ny` and `nxy` with
    /// the full rule, as the elastic stiffness is. Only `w` carries the term,
    /// so a constant `w` produces no geometric force.
    pub fn geometric_stiffness_matrix(&self, stress: InitialStress) -> Vec<Real> {
        let size = self.dofs.len();
        let mut local = vec![0.0; size * size];
        if !stress.nx.is_finite() || !stress.ny.is_finite() || !stress.nxy.is_finite() {
            return local;
        }
        if stress.nx == 0.0 && stress.ny == 0.0 && stress.nxy == 0.0 {
            return local;
        }
        let n_cp = self.patch.n_cp();
        let full = quadrature(
            &self.patch,
            self.patch.space_u().degree() + 1,
            self.patch.space_v().degree() + 1,
        );
        for &(u, v, parametric_weight) in &full {
            let mapping = mapping(&self.patch, &self.x, &self.y, u, v);
            let weight = parametric_weight * mapping.det;
            for row in 0..n_cp {
                let row_dof = row * DOF_PER_NODE + 2;
                for column in 0..n_cp {
                    let slope = stress.nx * mapping.dx[row] * mapping.dx[column]
                        + stress.ny * mapping.dy[row] * mapping.dy[column]
                        + stress.nxy
                            * (mapping.dx[row] * mapping.dy[column]
                                + mapping.dy[row] * mapping.dx[column]);
                    local[row_dof * size + column * DOF_PER_NODE + 2] += slope * weight;
                }
            }
        }
        transform_to_global(&self.axes, &local, size)
    }

    /// Internal force resultants at the parametric point `(u, v)`.
    pub fn forces_at(&self, d_global: &[Real], u: Real, v: Real) -> ShellForces {
        let d = self.to_local(d_global);
        let mapping = mapping(&self.patch, &self.x, &self.y, u, v);
        if !mapping.det.is_finite() || mapping.det <= 0.0 {
            return ShellForces::default();
        }
        let strain = b_times_d(&membrane_b(&mapping), &d);
        let membrane = mat_vec(&self.dm, &strain);
        let curvature = b_times_d(&bending_b(&mapping), &d);
        let moments = mat_vec(&self.db, &curvature);
        let shear = shear_b(&mapping);
        ShellForces {
            n11: membrane[0],
            n22: membrane[1],
            n12: membrane[2],
            m11: moments[0],
            m22: moments[1],
            m12: moments[2],
            v13: self.ds * dot_row(&shear[0], &d),
            v23: self.ds * dot_row(&shear[1], &d),
        }
    }

    fn to_global(&self, local: &[Real]) -> Vec<Real> {
        let transpose = self.axes.transpose();
        let mut out = vec![0.0; local.len()];
        for block in 0..local.len() / 3 {
            let vector = Vec3::new(local[3 * block], local[3 * block + 1], local[3 * block + 2]);
            let global = transpose.mul_vec(vector);
            out[3 * block] = global.x;
            out[3 * block + 1] = global.y;
            out[3 * block + 2] = global.z;
        }
        out
    }

    fn to_local(&self, global: &[Real]) -> Vec<Real> {
        assert_eq!(
            global.len(),
            self.dofs.len(),
            "a patch has six degrees of freedom per control point"
        );
        let mut out = vec![0.0; global.len()];
        for block in 0..global.len() / 3 {
            let vector = Vec3::new(
                global[3 * block],
                global[3 * block + 1],
                global[3 * block + 2],
            );
            let local = self.axes.mul_vec(vector);
            out[3 * block] = local.x;
            out[3 * block + 1] = local.y;
            out[3 * block + 2] = local.z;
        }
        out
    }

    /// Work-equivalent control-point loads of a uniform local pressure, in
    /// global axes.
    fn consistent_load(&self, q: Vec3) -> Vec<Real> {
        self.to_global(&self.local_consistent_load(q))
    }

    /// The same loads in the element's own axes.
    fn local_consistent_load(&self, q: Vec3) -> Vec<Real> {
        let mut local = vec![0.0; self.dofs.len()];
        let full = quadrature(
            &self.patch,
            self.patch.space_u().degree() + 1,
            self.patch.space_v().degree() + 1,
        );
        for &(u, v, parametric_weight) in &full {
            let mapping = mapping(&self.patch, &self.x, &self.y, u, v);
            let weight = parametric_weight * mapping.det;
            for (control_point, &value) in mapping.value.iter().enumerate() {
                let dof = control_point * DOF_PER_NODE;
                local[dof] += q.x * value * weight;
                local[dof + 1] += q.y * value * weight;
                local[dof + 2] += q.z * value * weight;
            }
        }
        local
    }
}

impl Element for IgaPatchElement {
    fn dofs(&self) -> &[usize] {
        &self.dofs
    }

    fn stiffness(&self) -> &[Real] {
        &self.k_global
    }

    fn axes(&self) -> &Mat3 {
        &self.axes
    }

    fn equivalent_load(&self, q: Vec3) -> Vec<Real> {
        self.consistent_load(q)
    }

    fn end_forces(&self, d: &[Real], q: Vec3) -> Result<Vec<Real>, ElementError> {
        let size = self.dofs.len();
        if d.len() != size {
            return Err(ElementError::DisplacementLength {
                expected: size,
                count: d.len(),
            });
        }
        let d_local = self.to_local(d);
        // Local stiffness against a local load, like the shell.
        let load = self.local_consistent_load(q);
        let mut forces = vec![0.0; size];
        for row in 0..size {
            let stress: Real = (0..size)
                .map(|column| self.k_local[row * size + column] * d_local[column])
                .sum();
            forces[row] = stress - load[row];
        }
        Ok(forces)
    }

    fn length(&self) -> Real {
        self.area.sqrt()
    }

    fn lumped_mass(&self) -> &[Real] {
        &self.mass
    }

    fn resultants(&self, d: &[Real]) -> Option<ShellForces> {
        // The midpoint is of the patch's own domain, which need not be [0, 1].
        let ((u0, u1), (v0, v1)) = self.patch.domain();
        Some(self.forces_at(d, 0.5 * (u0 + u1), 0.5 * (v0 + v1)))
    }

    fn geometric_stiffness(&self, stress: InitialStress) -> Option<Vec<Real>> {
        if !stress.nx.is_finite() || !stress.ny.is_finite() || !stress.nxy.is_finite() {
            return None;
        }
        Some(self.geometric_stiffness_matrix(stress))
    }
}

/// Element axes: 1 along the parametric tangent, 3 along the surface normal.
fn patch_axes(patch: &BSplinePatch) -> Result<Mat3, ElementError> {
    let ((u0, u1), (v0, v1)) = patch.domain();
    let (du, dv) = patch.tangents(0.5 * (u0 + u1), 0.5 * (v0 + v1));
    let normal = du
        .cross(dv)
        .normalized()
        .ok_or(ElementError::DegenerateArea)?;
    let projected = du - normal * du.dot(normal);
    let e1 = projected.normalized().ok_or(ElementError::DegenerateArea)?;
    let e2 = normal.cross(e1);
    Ok(Mat3::from_rows([
        e1.to_array(),
        e2.to_array(),
        normal.to_array(),
    ]))
}

/// Basis values and physical gradients at one parametric point.
struct Mapping {
    value: Vec<Real>,
    dx: Vec<Real>,
    dy: Vec<Real>,
    det: Real,
}

fn mapping(patch: &BSplinePatch, x: &[Real], y: &[Real], u: Real, v: Real) -> Mapping {
    let basis = patch.basis(u, v);
    let mut x_xi = 0.0;
    let mut y_xi = 0.0;
    let mut x_eta = 0.0;
    let mut y_eta = 0.0;
    for (((&du, &dv), &x), &y) in basis.du.iter().zip(&basis.dv).zip(x).zip(y) {
        x_xi += du * x;
        y_xi += du * y;
        x_eta += dv * x;
        y_eta += dv * y;
    }
    let det = x_xi * y_eta - y_xi * x_eta;
    let det_scale = x_xi.hypot(y_xi) * x_eta.hypot(y_eta);
    let inverse = if det.is_finite()
        && det_scale.is_finite()
        && det_scale > 0.0
        && det.abs() > 1.0e-15 * det_scale
    {
        1.0 / det
    } else {
        0.0
    };
    let dx = basis
        .du
        .iter()
        .zip(&basis.dv)
        .map(|(&du, &dv)| (y_eta * du - y_xi * dv) * inverse)
        .collect();
    let dy = basis
        .du
        .iter()
        .zip(&basis.dv)
        .map(|(&du, &dv)| (-x_eta * du + x_xi * dv) * inverse)
        .collect();
    Mapping {
        value: basis.values,
        dx,
        dy,
        det,
    }
}

/// Membrane strain–displacement matrix in local components.
fn membrane_b(mapping: &Mapping) -> [Vec<Real>; 3] {
    let size = mapping.dx.len() * DOF_PER_NODE;
    let mut b = [vec![0.0; size], vec![0.0; size], vec![0.0; size]];
    for (control_point, (&dx, &dy)) in mapping.dx.iter().zip(&mapping.dy).enumerate() {
        let u = control_point * DOF_PER_NODE;
        let v = u + 1;
        b[0][u] = dx;
        b[1][v] = dy;
        b[2][u] = dy;
        b[2][v] = dx;
    }
    b
}

/// Bending curvature–displacement matrix: `κ1 = -∂θy/∂1`, `κ2 = ∂θx/∂2`,
/// `κ12 = ∂θx/∂1 - ∂θy/∂2`.
fn bending_b(mapping: &Mapping) -> [Vec<Real>; 3] {
    let size = mapping.dx.len() * DOF_PER_NODE;
    let mut b = [vec![0.0; size], vec![0.0; size], vec![0.0; size]];
    for (control_point, (&dx, &dy)) in mapping.dx.iter().zip(&mapping.dy).enumerate() {
        let rx = control_point * DOF_PER_NODE + 3;
        let ry = control_point * DOF_PER_NODE + 4;
        b[0][ry] = -dx;
        b[1][rx] = dy;
        b[2][rx] = dx;
        b[2][ry] = -dy;
    }
    b
}

/// Transverse shear rows `γ13 = ∂w/∂1 + θy` and `γ23 = ∂w/∂2 - θx`.
fn shear_b(mapping: &Mapping) -> [Vec<Real>; 2] {
    let size = mapping.dx.len() * DOF_PER_NODE;
    let mut b = [vec![0.0; size], vec![0.0; size]];
    for (control_point, ((&dx, &dy), &value)) in mapping
        .dx
        .iter()
        .zip(&mapping.dy)
        .zip(&mapping.value)
        .enumerate()
    {
        let w = control_point * DOF_PER_NODE + 2;
        let rx = control_point * DOF_PER_NODE + 3;
        let ry = control_point * DOF_PER_NODE + 4;
        b[0][w] = dx;
        b[0][ry] += value;
        b[1][w] = dy;
        b[1][rx] -= value;
    }
    b
}

/// `aᵀ D b` for the three strain components of one control-point pair.
fn bilinear(d: &[[Real; 3]; 3], a: [Real; 3], b: [Real; 3]) -> Real {
    let mut sum = 0.0;
    for row in 0..3 {
        for column in 0..3 {
            sum += a[row] * d[row][column] * b[column];
        }
    }
    sum
}

/// Adds `Bᵀ D B` by control-point pairs. Membrane rows touch only `u` and
/// `v`, so the six-by-six block per pair comes from four three-vectors.
fn add_membrane(k: &mut [Real], mapping: &Mapping, d: &[[Real; 3]; 3], weight: Real, size: usize) {
    let n = mapping.dx.len();
    for a in 0..n {
        let bu_a = [mapping.dx[a], 0.0, mapping.dy[a]];
        let bv_a = [0.0, mapping.dy[a], mapping.dx[a]];
        for b in 0..n {
            let bu_b = [mapping.dx[b], 0.0, mapping.dy[b]];
            let bv_b = [0.0, mapping.dy[b], mapping.dx[b]];
            let row = a * DOF_PER_NODE;
            let column = b * DOF_PER_NODE;
            k[row * size + column] += weight * bilinear(d, bu_a, bu_b);
            k[row * size + column + 1] += weight * bilinear(d, bu_a, bv_b);
            k[(row + 1) * size + column] += weight * bilinear(d, bv_a, bu_b);
            k[(row + 1) * size + column + 1] += weight * bilinear(d, bv_a, bv_b);
        }
    }
}

/// Adds the bending block. Curvature rows touch only `θx` and `θy`.
fn add_bending(k: &mut [Real], mapping: &Mapping, d: &[[Real; 3]; 3], weight: Real, size: usize) {
    let n = mapping.dx.len();
    for a in 0..n {
        let rx_a = [0.0, mapping.dy[a], mapping.dx[a]];
        let ry_a = [-mapping.dx[a], 0.0, -mapping.dy[a]];
        for b in 0..n {
            let rx_b = [0.0, mapping.dy[b], mapping.dx[b]];
            let ry_b = [-mapping.dx[b], 0.0, -mapping.dy[b]];
            let row = a * DOF_PER_NODE + 3;
            let column = b * DOF_PER_NODE + 3;
            k[row * size + column] += weight * bilinear(d, rx_a, rx_b);
            k[row * size + column + 1] += weight * bilinear(d, rx_a, ry_b);
            k[(row + 1) * size + column] += weight * bilinear(d, ry_a, rx_b);
            k[(row + 1) * size + column + 1] += weight * bilinear(d, ry_a, ry_b);
        }
    }
}

/// Adds the shear block. The two strain rows touch `w`, `θx` and `θy`.
fn add_shear(k: &mut [Real], mapping: &Mapping, ds: Real, weight: Real, size: usize) {
    let n = mapping.dx.len();
    let components = [2usize, 3, 4];
    for a in 0..n {
        let rows_a = [
            [mapping.dx[a], mapping.dy[a]],
            [0.0, -mapping.value[a]],
            [mapping.value[a], 0.0],
        ];
        for b in 0..n {
            let rows_b = [
                [mapping.dx[b], mapping.dy[b]],
                [0.0, -mapping.value[b]],
                [mapping.value[b], 0.0],
            ];
            for (p, &row_component) in components.iter().enumerate() {
                for (q, &column_component) in components.iter().enumerate() {
                    let dot = rows_a[p][0] * rows_b[q][0] + rows_a[p][1] * rows_b[q][1];
                    k[(a * DOF_PER_NODE + row_component) * size
                        + b * DOF_PER_NODE
                        + column_component] += ds * weight * dot;
                }
            }
        }
    }
}

/// Turns a local matrix into global axes, block by block.
fn transform_to_global(axes: &Mat3, local: &[Real], size: usize) -> Vec<Real> {
    let mut global = vec![0.0; size * size];
    for row_block in 0..size / 3 {
        for column_block in 0..size / 3 {
            let rows = [0, 1, 2].map(|row| {
                [0, 1, 2]
                    .map(|column| local[(row_block * 3 + row) * size + column_block * 3 + column])
            });
            let transformed = axes.congruence(&Mat3::from_rows(rows));
            for row in 0..3 {
                for column in 0..3 {
                    global[(row_block * 3 + row) * size + column_block * 3 + column] =
                        transformed.row(row)[column];
                }
            }
        }
    }
    global
}

fn b_times_d(b: &[Vec<Real>; 3], d: &[Real]) -> [Real; 3] {
    let mut out = [0.0; 3];
    for (row, values) in b.iter().enumerate() {
        out[row] = values
            .iter()
            .zip(d)
            .map(|(value, displacement)| value * displacement)
            .sum();
    }
    out
}

fn mat_vec(m: &[[Real; 3]; 3], v: &[Real; 3]) -> [Real; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

fn dot_row(row: &[Real], d: &[Real]) -> Real {
    row.iter().zip(d).map(|(a, b)| a * b).sum()
}

/// Gauss points over every knot span, with the parametric weight of each.
///
/// A patch with interior knots is integrated span by span: a single rule over
/// the whole domain would miss the basis functions whose support does not
/// reach those few points.
fn quadrature(patch: &BSplinePatch, points_u: usize, points_v: usize) -> Vec<(Real, Real, Real)> {
    let (nodes_u, weights_u) = gauss_rule(points_u);
    let (nodes_v, weights_v) = gauss_rule(points_v);
    let spans_u = patch.space_u().knot_spans();
    let spans_v = patch.space_v().knot_spans();
    let mut points =
        Vec::with_capacity(spans_u.len() * spans_v.len() * nodes_u.len() * nodes_v.len());
    for &(u0, u1) in &spans_u {
        for &(v0, v1) in &spans_v {
            let scale_u = 0.5 * (u1 - u0);
            let scale_v = 0.5 * (v1 - v0);
            for (iu, &node_u) in nodes_u.iter().enumerate() {
                for (iv, &node_v) in nodes_v.iter().enumerate() {
                    points.push((
                        0.5 * ((u1 - u0) * node_u + u0 + u1),
                        0.5 * ((v1 - v0) * node_v + v0 + v1),
                        weights_u[iu] * weights_v[iv] * scale_u * scale_v,
                    ));
                }
            }
        }
    }
    points
}

/// Gauss–Legendre nodes and weights on `[-1, 1]`.
///
/// The spline degree sets the rule at run time, so the nodes are computed
/// rather than tabulated. Newton's method converges in a handful of steps for
/// the degrees a patch uses.
fn gauss_rule(count: usize) -> (Vec<Real>, Vec<Real>) {
    let count = count.max(1);
    let mut nodes = vec![0.0; count];
    let mut weights = vec![0.0; count];
    let half = count.div_ceil(2);
    for index in 0..half {
        let mut x = (std::f64::consts::PI * (index as Real + 0.75) / (count as Real + 0.5)).cos();
        for _ in 0..20 {
            let (polynomial, derivative) = legendre(count, x);
            let step = polynomial / derivative;
            x -= step;
            if step.abs() < 1.0e-15 {
                break;
            }
        }
        let (_, derivative) = legendre(count, x);
        let weight = 2.0 / ((1.0 - x * x) * derivative * derivative);
        nodes[index] = -x;
        weights[index] = weight;
        nodes[count - 1 - index] = x;
        weights[count - 1 - index] = weight;
    }
    (nodes, weights)
}

/// Legendre polynomial and its derivative at `x`.
fn legendre(n: usize, x: Real) -> (Real, Real) {
    let mut previous = 1.0;
    let mut current = x;
    for order in 2..=n {
        let next = (((2 * order - 1) as Real * x * current) - ((order - 1) as Real * previous))
            / order as Real;
        previous = current;
        current = next;
    }
    if n == 0 {
        return (1.0, 0.0);
    }
    let derivative = (n as Real) * (x * current - previous) / (x * x - 1.0);
    (current, derivative)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Material, MaterialId};

    const MODULUS: Real = 210_000_000.0;
    const POISSON: Real = 0.3;
    const THICKNESS: Real = 0.1;

    fn material() -> Material {
        Material::new(MaterialId::new(1), "S355", 7850.0, MODULUS, POISSON)
    }

    /// A rectangular control net on the global xy plane. For degree two the
    /// evenly spaced net reproduces the rectangle exactly.
    fn rectangle(width: Real, height: Real, degree_u: usize, degree_v: usize) -> BSplinePatch {
        let rows = degree_u + 1;
        let columns = degree_v + 1;
        let mut net = Vec::with_capacity(rows);
        for row in 0..rows {
            let mut points = Vec::with_capacity(columns);
            for column in 0..columns {
                let x = width * row as Real / (rows - 1) as Real;
                let y = height * column as Real / (columns - 1) as Real;
                points.push(Vec3::new(x, y, 0.0));
            }
            net.push(points);
        }
        BSplinePatch::from_grid(&net, degree_u, degree_v).expect("a rectangular net")
    }

    /// A quadratic strip with one interior knot in `u`: four control points
    /// placed at the Greville abscissae so the map stays linear across the
    /// knot. The end basis functions integrate to a sixth of the line, the
    /// interior ones to a third.
    fn quadratic_strip(width: Real, height: Real) -> BSplinePatch {
        let mut net = Vec::with_capacity(4);
        for fraction in [0.0, 0.25, 0.75, 1.0] {
            let x = width * fraction;
            net.push(vec![Vec3::new(x, 0.0, 0.0), Vec3::new(x, height, 0.0)]);
        }
        BSplinePatch::from_grid(&net, 2, 1).expect("a quadratic strip")
    }

    /// A rectangular net rotated about global X, so the patch normal leaves
    /// the xy plane.
    fn rotated_rectangle(width: Real, height: Real, angle: Real) -> BSplinePatch {
        let (sin, cos) = angle.sin_cos();
        let point = |x: Real, y: Real| Vec3::new(x, y * cos, y * sin);
        let net = vec![
            vec![point(0.0, 0.0), point(0.0, height)],
            vec![point(width, 0.0), point(width, height)],
        ];
        BSplinePatch::from_grid(&net, 1, 1).expect("a rotated rectangular net")
    }

    fn element(patch: BSplinePatch) -> IgaPatchElement {
        let nodes: Vec<usize> = (0..patch.n_cp()).collect();
        IgaPatchElement::new(patch, THICKNESS, &material(), &nodes)
            .expect("a flat patch with a positive thickness")
    }

    fn control_points(element: &IgaPatchElement) -> Vec<Vec3> {
        element
            .patch
            .control_net()
            .iter()
            .flatten()
            .copied()
            .collect()
    }

    fn field(
        element: &IgaPatchElement,
        mut value: impl FnMut(Vec3) -> [Real; DOF_PER_NODE],
    ) -> Vec<Real> {
        let mut d = Vec::new();
        for point in control_points(element) {
            d.extend_from_slice(&value(point));
        }
        d
    }

    fn largest_stiffness(element: &IgaPatchElement) -> Real {
        element
            .local_stiffness()
            .iter()
            .fold(0.0_f64, |largest, value| largest.max(value.abs()))
    }

    #[test]
    fn the_gauss_rule_integrates_polynomials_exactly() {
        let (nodes, weights) = gauss_rule(3);
        let quadratic: Real = weights
            .iter()
            .zip(&nodes)
            .map(|(weight, node)| weight * node * node)
            .sum();
        let quartic: Real = weights
            .iter()
            .zip(&nodes)
            .map(|(weight, node)| weight * node * node * node * node)
            .sum();
        assert!((weights.iter().sum::<Real>() - 2.0).abs() < 1.0e-14);
        assert!((quadratic - 2.0 / 3.0).abs() < 1.0e-14);
        assert!((quartic - 2.0 / 5.0).abs() < 1.0e-14);
    }

    #[test]
    fn a_constant_strain_field_gives_constant_stress() {
        let element = element(rectangle(3.0, 2.0, 1, 1));
        assert!((element.area() - 6.0).abs() < 1.0e-12);

        let strain = 1.0e-4;
        // Uniaxial stress: the transverse strain removes the transverse
        // stress, so `n11` is the only resultant left.
        let d = field(&element, |point| {
            let mut values = [0.0; DOF_PER_NODE];
            values[0] = strain * point.x;
            values[1] = -POISSON * strain * point.y;
            values
        });
        let resultant = MODULUS * THICKNESS * strain;
        let centre = element.forces_at(&d, 0.5, 0.5);
        let corner = element.forces_at(&d, 0.9, 0.2);
        assert!(
            (centre.n11 - resultant).abs() < 1.0e-9 * resultant,
            "{centre:?}"
        );
        assert!(
            (corner.n11 - resultant).abs() < 1.0e-9 * resultant,
            "{corner:?}"
        );
        assert!(centre.n22.abs() < 1.0e-9 * resultant);
        assert!(centre.n12.abs() < 1.0e-9 * resultant);
    }

    fn plate_rigidity() -> Real {
        MODULUS * THICKNESS * THICKNESS * THICKNESS / (12.0 * (1.0 - POISSON * POISSON))
    }

    /// Kirchhoff field on a quadratic patch: `w` is quadratic in the in-plane
    /// coordinates and the rotations are its slopes, so the transverse shear
    /// vanishes.
    ///
    /// A quadratic polynomial is not reproduced by sampling it at the control
    /// points, so `w` is written in Bernstein form: `[c/4, -c/4, c/4]` along
    /// each direction gives `c (ξ - 1/2)²`.
    fn curvature_field(
        element: &IgaPatchElement,
        width: Real,
        height: Real,
        k11: Real,
        k22: Real,
    ) -> Vec<Real> {
        let c11 = 0.5 * k11 * width * width;
        let c22 = 0.5 * k22 * height * height;
        let along_u = [0.25 * c11, -0.25 * c11, 0.25 * c11];
        let along_v = [0.25 * c22, -0.25 * c22, 0.25 * c22];
        let n_v = element.patch.n_v();
        let mut d = vec![0.0; element.dofs.len()];
        for (iu, &control_u) in along_u.iter().enumerate() {
            for (iv, &control_v) in along_v.iter().enumerate() {
                let dof = (iu * n_v + iv) * DOF_PER_NODE;
                let x = width * (iu as Real / 2.0 - 0.5);
                let y = height * (iv as Real / 2.0 - 0.5);
                d[dof + 2] = control_u + control_v;
                d[dof + 3] = k22 * y;
                d[dof + 4] = -k11 * x;
            }
        }
        d
    }

    #[test]
    fn a_constant_curvature_field_gives_the_plate_moments() {
        let element = element(rectangle(3.0, 2.0, 2, 2));
        let k11 = 1.0e-3;
        let k22 = -4.0e-4;
        let d = curvature_field(&element, 3.0, 2.0, k11, k22);

        let rigidity = plate_rigidity();
        let allowed = 1.0e-9 * rigidity * (k11.abs() + k22.abs());
        let forces = element.forces_at(&d, 0.5, 0.5);
        let m11 = rigidity * (k11 + POISSON * k22);
        let m22 = rigidity * (k22 + POISSON * k11);
        assert!((forces.m11 - m11).abs() < allowed, "{forces:?}");
        assert!((forces.m22 - m22).abs() < allowed, "{forces:?}");
        assert!(forces.m12.abs() < allowed, "{forces:?}");
    }

    #[test]
    fn a_kirchhoff_field_carries_no_transverse_shear() {
        let element = element(rectangle(3.0, 2.0, 2, 2));
        let k11 = 1.0e-3;
        let k22 = -4.0e-4;
        let d = curvature_field(&element, 3.0, 2.0, k11, k22);

        let allowed = 1.0e-9 * element.ds * (k11.abs() + k22.abs()) * 3.0;
        let forces = element.forces_at(&d, 0.4, 0.7);
        assert!(forces.v13.abs() < allowed, "{forces:?}");
        assert!(forces.v23.abs() < allowed, "{forces:?}");
    }

    #[test]
    fn a_rigid_translation_carries_no_force() {
        let element = element(rectangle(3.0, 2.0, 2, 2));
        let d = field(&element, |_| {
            let mut values = [0.0; DOF_PER_NODE];
            values[0] = 1.5;
            values[1] = -0.5;
            values[2] = 0.7;
            values
        });
        let forces = element
            .end_forces(&d, Vec3::ZERO)
            .expect("matching displacement length");
        let allowed = 1.0e-9 * largest_stiffness(&element);
        for force in forces {
            assert!(force.abs() < allowed, "rigid force {force}");
        }
    }

    #[test]
    fn the_lumped_mass_integrates_the_basis() {
        let element = element(quadratic_strip(3.0, 2.0));
        let mass = element.lumped_mass();
        let expected = 7850.0 * THICKNESS * 6.0 / 1000.0;
        let total: Real = (0..8).map(|cp| mass[cp * DOF_PER_NODE]).sum();
        assert!((total - expected).abs() < 1.0e-9 * expected, "{total}");

        // Across one interior knot the end shares integrate to half of the
        // interior ones; an equal split would make all four the same.
        let end = mass[0];
        let interior = mass[2 * DOF_PER_NODE];
        assert!(
            (interior - 2.0 * end).abs() < 1.0e-9 * interior,
            "end {end} interior {interior}"
        );
        // Rotary inertia carries the same share as translation.
        assert!((mass[2 * DOF_PER_NODE + 3] / mass[3] - 2.0).abs() < 1.0e-9);
        for control_point in 0..mass.len() / DOF_PER_NODE {
            let base = control_point * DOF_PER_NODE;
            assert!(mass[base + 3] > 0.0);
            assert!(mass[base + 4] > 0.0);
            assert_eq!(mass[base + 5], 0.0);
        }
    }

    #[test]
    fn a_patch_out_of_plane_uses_its_own_axes() {
        let angle = 0.6;
        let element = element(rotated_rectangle(3.0, 2.0, angle));
        let axes = element.axes();
        let normal = Vec3::new(0.0, -angle.sin(), angle.cos());
        assert!((Vec3::from_array(axes.row(2)) - normal).norm() < 1.0e-12);
        for row in 0..3 {
            for column in 0..3 {
                let a = Vec3::from_array(axes.row(row));
                let b = Vec3::from_array(axes.row(column));
                let expected = if row == column { 1.0 } else { 0.0 };
                assert!((a.dot(b) - expected).abs() < 1.0e-12);
            }
        }

        // Uniaxial stress along the patch's own 1 axis, written as a global
        // displacement field. If the axes or the transform were wrong, the
        // transverse stress would not cancel.
        let e1 = Vec3::from_array(axes.row(0));
        let e2 = Vec3::from_array(axes.row(1));
        let strain = 1.0e-4;
        let points = control_points(&element);
        let mut d = vec![0.0; element.dofs.len()];
        for (cp, point) in points.iter().enumerate() {
            let displacement =
                e1 * (strain * point.dot(e1)) - e2 * (POISSON * strain * point.dot(e2));
            d[cp * DOF_PER_NODE] = displacement.x;
            d[cp * DOF_PER_NODE + 1] = displacement.y;
            d[cp * DOF_PER_NODE + 2] = displacement.z;
        }
        let resultant = MODULUS * THICKNESS * strain;
        let forces = element.forces_at(&d, 0.5, 0.5);
        assert!(
            (forces.n11 - resultant).abs() < 1.0e-9 * resultant,
            "{forces:?}"
        );
        assert!(forces.n22.abs() < 1.0e-9 * resultant, "{forces:?}");
        assert!(forces.n12.abs() < 1.0e-9 * resultant, "{forces:?}");

        let translation = field(&element, |_| {
            let mut values = [0.0; DOF_PER_NODE];
            values[0] = 1.5;
            values[1] = -0.5;
            values[2] = 0.7;
            values
        });
        let allowed = 1.0e-9 * largest_stiffness(&element);
        for force in element
            .end_forces(&translation, Vec3::ZERO)
            .expect("matching displacement length")
        {
            assert!(force.abs() < allowed, "rigid force {force}");
        }
    }

    #[test]
    fn the_patch_uses_the_shell_dof_order() {
        let patch = rectangle(3.0, 2.0, 2, 2);
        let element = element(patch);
        let formulation: &dyn Element = &element;
        assert_eq!(formulation.dofs().len(), 9 * DOF_PER_NODE);
        assert_eq!(formulation.dofs()[0], 0);
        assert_eq!(formulation.dofs()[2 * DOF_PER_NODE], 2 * DOF_PER_NODE);
        assert_eq!(formulation.stiffness().len(), 54 * 54);
        assert!((element.area() - 6.0).abs() < 1.0e-12);
        assert_eq!(element.thickness(), THICKNESS);
    }

    #[test]
    fn the_stiffness_is_symmetric() {
        let element = element(rectangle(2.0, 1.0, 2, 1));
        let size = element.dofs.len();
        let stiffness = element.local_stiffness();
        let allowed = 1.0e-12 * largest_stiffness(&element);
        for row in 0..size {
            for column in 0..size {
                let a = stiffness[row * size + column];
                let b = stiffness[column * size + row];
                assert!((a - b).abs() <= allowed, "entries {a} and {b} differ");
            }
        }
    }

    #[test]
    fn a_pressure_reaches_every_control_point() {
        let element = element(rectangle(3.0, 2.0, 2, 2));
        let load = element.equivalent_load(Vec3::new(0.0, 0.0, -2.0));
        let total: Real = (0..element.dofs.len() / DOF_PER_NODE)
            .map(|control_point| load[control_point * DOF_PER_NODE + 2])
            .sum();
        assert!((total + 12.0).abs() < 1.0e-9, "{total}");
        for control_point in 0..element.dofs.len() / DOF_PER_NODE {
            assert!(load[control_point * DOF_PER_NODE].abs() < 1.0e-12);
            assert!(load[control_point * DOF_PER_NODE + 1].abs() < 1.0e-12);
        }
    }

    #[test]
    fn a_wrong_node_count_is_rejected() {
        let patch = rectangle(3.0, 2.0, 1, 1);
        assert!(matches!(
            IgaPatchElement::new(patch, THICKNESS, &material(), &[0, 1, 2]),
            Err(ElementError::NodeCount {
                expected: 4,
                count: 3
            })
        ));
    }
    #[test]
    fn a_rotated_patch_balances_a_pressure_it_cannot_move_under() {
        // The stiffness is local and so is the load subtracted from it; a
        // global load here would come out rotated.
        let element = element(rotated_rectangle(2.0, 2.0, std::f64::consts::FRAC_PI_6));
        let q = Vec3::new(0.0, 0.0, -1.0);
        let held = vec![0.0; element.dofs().len()];
        let forces = element
            .end_forces(&held, q)
            .expect("matching displacement length");

        let mut total = Vec3::ZERO;
        for point in 0..element.dofs().len() / DOF_PER_NODE {
            total.x += forces[point * DOF_PER_NODE];
            total.y += forces[point * DOF_PER_NODE + 1];
            total.z += forces[point * DOF_PER_NODE + 2];
        }
        // A 2 by 2 patch: the applied resultant is 4·q in local axes.
        assert!((total.x - 0.0).abs() < 1.0e-9, "{total:?}");
        assert!((total.y - 0.0).abs() < 1.0e-9, "{total:?}");
        assert!((total.z - 4.0).abs() < 1.0e-9, "{total:?}");
    }

    #[test]
    fn the_resultants_are_taken_at_the_middle_of_the_patch_domain() {
        // Knots of [0, 2] and [0, 3] put the parametric midpoint at (1, 1.5),
        // not at (0.5, 0.5) where it would sit outside the patch.
        let knots_u = vec![0.0, 0.0, 2.0, 2.0];
        let knots_v = vec![0.0, 0.0, 3.0, 3.0];
        let net = vec![
            vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 2.0, 0.0)],
            vec![Vec3::new(2.0, 0.0, 0.0), Vec3::new(2.0, 2.0, 0.0)],
        ];
        let patch = BSplinePatch::from_knots(&net, knots_u, knots_v)
            .expect("a rectangular patch with scaled knots");
        assert_eq!(patch.domain(), ((0.0, 2.0), (0.0, 3.0)));
        let element = element(patch);

        let held = vec![0.0; element.dofs().len()];
        let reported = element.resultants(&held).expect("a shell quantity");
        let middle = element.forces_at(&held, 1.0, 1.5);
        assert_eq!(reported, middle);
    }

    #[test]
    fn bad_density_and_folded_nets_are_rejected() {
        let patch = rectangle(3.0, 2.0, 1, 1);
        let nodes = [0, 1, 2, 3];
        let mut bad_density = material();
        bad_density.density = -1.0;
        assert!(matches!(
            IgaPatchElement::new(patch.clone(), THICKNESS, &bad_density, &nodes),
            Err(ElementError::InvalidDensity { .. })
        ));
        bad_density.density = f64::NAN;
        assert!(matches!(
            IgaPatchElement::new(patch, THICKNESS, &bad_density, &nodes),
            Err(ElementError::InvalidDensity { .. })
        ));

        let folded = BSplinePatch::from_grid(
            &[
                vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(2.0, 0.0, 0.0)],
                vec![Vec3::new(0.9, 1.0, 0.0), Vec3::new(0.1, 1.0, 0.0)],
            ],
            1,
            1,
        )
        .expect("a grid with an inverted top edge");
        assert!(matches!(
            IgaPatchElement::new(folded, THICKNESS, &material(), &nodes),
            Err(ElementError::ClockwiseOrdering)
        ));
    }

    #[test]
    fn concave_control_nets_are_rejected() {
        let nodes = [0, 1, 2, 3];
        // Positive Jacobian at all 2×2 Gauss points (min ≈ +0.6876),
        // negative at corner (1, 1) (det = -0.20).
        let concave = BSplinePatch::from_grid(
            &[
                vec![Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 2.0, 0.0)],
                vec![Vec3::new(2.0, 0.0, 0.0), Vec3::new(0.95, 0.95, 0.0)],
            ],
            1,
            1,
        )
        .expect("a concave bilinear control net");
        assert!(matches!(
            IgaPatchElement::new(concave, THICKNESS, &material(), &nodes),
            Err(ElementError::ClockwiseOrdering)
        ));
    }

    #[test]
    fn end_forces_rejects_wrong_displacement_length() {
        let element = element(rectangle(3.0, 2.0, 1, 1));
        assert!(matches!(
            element.end_forces(&[0.0; 1], Vec3::ZERO),
            Err(ElementError::DisplacementLength { .. })
        ));
    }

    fn quadratic_form(matrix: &[Real], size: usize, d: &[Real]) -> Real {
        let mut sum = 0.0;
        for row in 0..size {
            for column in 0..size {
                sum += d[row] * matrix[row * size + column] * d[column];
            }
        }
        sum
    }

    #[test]
    fn geometric_stiffness_is_symmetric_and_follows_the_stress_sign() {
        let element = element(rectangle(2.0, 2.0, 2, 2));
        let size = element.dofs().len();
        let matrix = element.geometric_stiffness_matrix(InitialStress::membrane(100.0, 0.0, 0.0));
        let peak = matrix
            .iter()
            .fold(0.0_f64, |largest, value| largest.max(value.abs()));
        assert!(peak > 0.0);
        for row in 0..size {
            for column in 0..size {
                let a = matrix[row * size + column];
                let b = matrix[column * size + row];
                assert!(
                    (a - b).abs() <= 1.0e-9 * peak,
                    "entries {a} and {b} differ"
                );
            }
        }

        // A uniform transverse translation moves every control point alike, so
        // every slope is zero and the geometric energy vanishes.
        let mut translation = vec![0.0; size];
        for control_point in 0..size / DOF_PER_NODE {
            translation[control_point * DOF_PER_NODE + 2] = 1.0;
        }
        let rigid_energy = quadratic_form(&matrix, size, &translation);
        assert!(
            rigid_energy.abs() <= 1.0e-9 * peak * size as Real,
            "rigid energy {rigid_energy}"
        );

        let mut d = vec![0.0; size];
        for (control_point, point) in control_points(&element).iter().enumerate() {
            d[control_point * DOF_PER_NODE + 2] = point.x * point.x;
        }
        let tension = quadratic_form(&matrix, size, &d);
        let compression_matrix =
            element.geometric_stiffness_matrix(InitialStress::membrane(-100.0, 0.0, 0.0));
        let compression = quadratic_form(&compression_matrix, size, &d);
        assert!(tension > 0.0, "{tension}");
        assert!((tension + compression).abs() <= 1.0e-9 * tension, "the sign must flip with the stress");
    }

    #[test]
    fn non_finite_initial_stress_is_rejected() {
        let element = element(rectangle(2.0, 2.0, 2, 2));
        let formulation: &dyn Element = &element;
        for stress in [
            InitialStress::membrane(f64::NAN, 0.0, 0.0),
            InitialStress::membrane(0.0, f64::NAN, 0.0),
            InitialStress::membrane(0.0, 0.0, f64::NAN),
            InitialStress::membrane(f64::INFINITY, 0.0, 0.0),
            InitialStress::membrane(0.0, f64::NEG_INFINITY, 0.0),
            InitialStress::membrane(0.0, 0.0, f64::INFINITY),
        ] {
            assert!(formulation.geometric_stiffness(stress).is_none());
            assert!(element
                .geometric_stiffness_matrix(stress)
                .iter()
                .all(|value| value.is_finite()));
        }
    }
}
