# Shell and IGA formulations

This document records the two area formulations in `nodris-core` as they stand
at the end of Phase 4: the four-node shell and the isogeometric patch. It covers
the local axes, the kinematics, the assumed shear field, the initial-stress
matrix and the things neither formulation models. The shared element contract
is in
[NUMERICAL-KERNEL-ELEMENT-INTENT.md](NUMERICAL-KERNEL-ELEMENT-INTENT.md); the
solver contract is in [Solver guarantees and limits](SOLVER-GUARANTEES.md).

The implementations are
[`element/shell4.rs`](../crates/nodris-core/src/element/shell4.rs) and
[`element/iga_patch.rs`](../crates/nodris-core/src/element/iga_patch.rs). Both
build on the spline geometry in
[`spline/`](../crates/nodris-core/src/spline/mod.rs).

---

## Why there are two formulations

A four-node shell is the cheap, mesh-friendly formulation: any quadrilateral
area object becomes one element, and refinement is a re-mesh. A patch carries
its own spline basis, so the geometry is exact at any refinement and the
displacement space is smoother than a bilinear quad allows.

They are not alternatives in the model; a single model may contain both, and
ties may join them. That is only possible because they share three things:

| Shared | Consequence |
|---|---|
| the six-DOF-per-node order `[u, v, w, θx, θy, θz]` | one global DOF map serves both |
| `ShellForces` for the resultants | result tables, contours and design checks do not branch on formulation |
| `InitialStress` for the geometric stiffness | one second-order path drives both |

## Degrees of freedom

Both formulations use the frame's node order. A shell has four joints and
therefore 24 DOFs; a patch has one control point per basis function and
therefore `6 · n_cp`.

The drilling rotation `θz` carries no stiffness in either formulation. The
assembler deactivates a free DOF with a zero diagonal, so the drilling rotation
is removed rather than stabilised by a penalty. A penalty would hide a modelling
error instead of reporting it, and it would corrupt the conditioning the banded
solver depends on.

## Local axes

Both formulations report the direction cosines of their local triad as the rows
of `axes()`, in the order 1, 2, 3.

### Shell

- Axis 3 is Newell's polygon normal. Averaging the four corner triangles makes
  the normal well defined for a mildly warped quad, where a single cross product
  of two edges would not be.
- Axis 1 is the first edge, projected into the element plane and normalised.
  The first edge that has a non-zero projection is used, so a quad with one
  collapsed edge still gets a triad.
- Axis 2 completes the right-handed triad, `e2 = n × e1`.
- A joint listing whose normal has a negative global-Z component is rejected
  with `ElementError::ClockwiseOrdering`. A mirrored shell would take pressure
  on the wrong face and report bending with the wrong sign, so refusal is the
  honest answer.
- A listing that gives a negative Jacobian at any Gauss point is rejected with
  the same `ClockwiseOrdering` variant, which catches a crossed quad that is not
  simply clockwise.

### Patch

- The two parametric tangents are evaluated at the patch centre.
- Axis 3 is `∂x/∂u × ∂x/∂v`, normalised.
- Axis 1 is `∂x/∂u`, projected into the plane and normalised.
- Axis 2 is `n × e1`.
- A quadrature point whose Jacobian is non-positive or non-finite is rejected
  with `ElementError::DegenerateArea`. A patch has no "clockwise" to detect: the
  parametric orientation is fixed by the control net, so the failure mode is a
  collapsed or folded map, not a mirrored listing.

### The projection both formulations share

The shell projects its four joints onto a best-fit plane through the centroid.
The patch projects its control net onto the plane through the patch centre
spanned by the two tangents. Both then solve the element in two dimensions.

A mildly warped quad and a mildly curved patch therefore behave as their flat
projection. This is the standard flat-shell approximation, and it is the single
largest idealisation in the formulation.

## Kinematics

Membrane and bending are treated as independent fields added together; the
element is a flat shell, not a curved one.

| Field | Strain measure |
|---|---|
| membrane | `ε11 = ∂u/∂1`, `ε22 = ∂v/∂2`, `γ12 = ∂u/∂2 + ∂v/∂1` |
| bending | `κ1 = -∂θy/∂1`, `κ2 = ∂θx/∂2`, `κ12 = ∂θx/∂1 - ∂θy/∂2` |
| transverse shear | `γ13 = ∂w/∂1 + θy`, `γ23 = ∂w/∂2 - θx` |

The membrane and bending rigidities are the plane-stress matrices for `E·t` and
`E·t³/12`; the shear rigidity is `(5/6)·G·t`. The 5/6 factor is the standard
rectangular-section shear correction. There is no shear correction option: a
sandwich or a very thick section is outside what this element claims.

The bending measure is the one that makes `m11` the moment conjugate to `κ1`,
which is a moment about local 2. `ShellForces` names its fields accordingly.

## Transverse shear: two different answers to locking

A displacement-based Mindlin plate over-stiffens as the thickness goes to zero:
the shear energy refuses to vanish because the discrete field cannot represent
the Kirchhoff constraint. Both formulations avoid that, by different means.

### Shell: MITC4 assumed strain

The shell samples the *covariant* shear at the four edge midpoints — the MITC4
tying points — and interpolates those values bilinearly to the Gauss points:

```text
γ_ξ(ξ, η) = ½(1 − η)·γ_ξ(bottom) + ½(1 + η)·γ_ξ(top)
γ_η(ξ, η) = ½(1 − ξ)·γ_η(left)   + ½(1 + ξ)·γ_η(right)
```

The covariant values are then mapped to physical components with the inverse
Jacobian, so the assumed field is consistent for a distorted quad. Because the
assumed field is chosen rather than derived from the displacement interpolation,
the element passes the thin-plate limit without a reduced rule.

### Patch: selective reduced integration

The patch does not assume a shear field. It integrates membrane and bending
with the full rule for the spline degree and the shear term with one order less,
so the shear energy cannot over-constrain a thin patch. Under-integrating only
the shear term is the isogeometric counterpart of MITC: the membrane and bending
terms keep full rank, which is what a uniform reduced rule would destroy.

The two are not interchangeable. Do not move the shell to a reduced rule to
"match" the patch, or the shell's membrane block will develop spurious zero
energy modes.

## Quadrature

| Formulation | Membrane | Bending | Shear |
|---|---|---|---|
| shell | 2 × 2 Gauss | 2 × 2 Gauss | 2 × 2 Gauss on the assumed field |
| patch | `(p_u+1) × (p_v+1)` per span | same | one order less, at least one point per span |

The patch integrates span by span over the non-empty knot intervals. A single
rule over the whole parametric domain would miss the basis functions whose
support does not reach those few points, and the resulting matrix would be
silently rank deficient. Gauss nodes and weights are computed at run time from
the degree rather than tabulated, because the degree is a property of the patch.

## Geometric stiffness

`geometric_stiffness` returns `Some` for both formulations, including the zero
matrix when the resultants are zero.

The term is the Kirchhoff-limit initial-stress matrix: the transverse slopes of
`w` are integrated against the membrane resultants.

```text
K_g,ab = ∫ ( nx·w_,1ᵃ·w_,1ᵇ + ny·w_,2ᵃ·w_,2ᵇ
           + nxy·(w_,1ᵃ·w_,2ᵇ + w_,2ᵃ·w_,1ᵇ) ) dA
```

Three consequences follow, and all three are pinned by tests:

- **Only `w` carries the term.** The rotations, the membrane displacements and
  the drilling rotation get no geometric stiffness. A constant `w` field
  therefore produces no geometric force, and a rigid translation is force-free.
- **The matrix is linear in the resultants.** Doubling `nx` doubles the term.
  Tension stiffens the plate; compression softens it and eventually produces a
  buckling load.
- **The axial components of `InitialStress` are ignored.** A shell reads `nx`,
  `ny` and `nxy`; the `axial` field belongs to a member.

The shell uses the same 2 × 2 rule as its elastic stiffness; the patch uses the
full rule. Neither uses the reduced shear rule here, because the term contains no
shear.

This is the "Kirchhoff-limit" form in a specific sense: the rotations are not
slaved to the slopes, so the matrix is only the leading term of the exact
initial-stress operator for a Mindlin plate. It is what a linear buckling
analysis of a thin plate needs, and it is not sufficient for a thick-plate
second-order analysis where the transverse shear deformation carries a
significant part of the destabilising work.

## Sign conventions

| Quantity | Positive when |
|---|---|
| `n11`, `n22` | tension, per unit width |
| `n12` | positive shear on the positive 1 face acting along 2 |
| `m11` | the positive 3 face is in tension under bending about local 2 |
| `m22` | the positive 3 face is in tension under bending about local 1 |
| `m12` | twisting moment consistent with the `κ12` measure above |
| `v13`, `v23` | transverse shear on the positive 1 or 2 face, along 3 |
| pressure | a positive `q.z` in local axes pushes along positive 3 |

`end_forces` returns `f = k·d − p` in local axes, exactly as the frame does, so
a consumer does not need to know which formulation produced the vector.

## Loads and mass

`equivalent_load` produces work-equivalent nodal loads for a uniform local
pressure. The bilinear and spline shape functions both give nodal forces only,
never nodal moments, so a pressure never produces an applied couple.

Lumped mass differs between the two, and deliberately:

- The shell splits its translational mass into four equal quarters, because the
  four bilinear basis functions integrate alike over a quad.
- The patch assigns each control point its `∫ N_A dA` share. Those shares sum to
  the area because the basis partitions to unity, but they are equal only when
  every basis function integrates alike — which holds over a single span and not
  across an interior knot. An equal split would put the wrong mass on a patch
  with interior knots.

Rotary inertia is included in both, with the same share as translation. A
Mindlin element needs a positive rotational mass or the eigenproblem is singular
on the rotations.

## What is not modelled

These are boundaries, not bugs. A model that relies on any of them is outside
the formulation's valid range.

- **Strong warping.** A quad or a patch is flattened before it is solved. A
  folded or strongly curved area must be split into several elements; the
  projection makes one element behave as its flat shadow, and the error grows
  with the out-of-plane deviation, not with the mesh size.
- **Membrane–bending coupling.** A genuinely curved shell couples membrane
  action to bending through its curvature. The flat formulation has no such
  term. A curved surface is represented as a facet model, so its membrane and
  bending responses are independent until the facets are assembled. This is the
  same limitation as any flat-shell element and it is the reason a coarse
  curved model is too flexible in bending and too stiff in membrane action.
- **Drilling stiffness.** `θz` has no term. It is deactivated, not stabilised.
- **Through-thickness behaviour.** No transverse normal stress, no layered or
  composite sections, no plasticity, no through-thickness shear distribution.
- **Geometric nonlinearity beyond initial stress.** The second-order path is a
  linearised eigenvalue or a P-Delta iteration on the initial-stress matrix.
  Large rotations and finite membrane strain are not modelled.
- **Trimming and non-tensor-product topology.** A patch is a full tensor-product
  rectangle. A trimmed patch, a T-spline or an unstructured spline mesh is not
  representable.
- **Higher than first derivatives.** The spline basis provides values and first
  parametric derivatives. A formulation that needs second derivatives would need
  an extension, and the current elements do not.
- **A downward-facing shell listing.** The shell's orientation check uses the
  global-Z component of the normal, so a plate whose normal points below the
  horizontal is refused. Reorder the joints to model it. The patch has no such
  rule; its orientation comes from the control net.

## What the tests pin

| Rule | Where |
|---|---|
| Membrane constant strain and edge traction | `element/shell4.rs` |
| Plate moments from a constant curvature field | `element/shell4.rs` |
| Kirchhoff field carries no transverse shear | `element/shell4.rs` |
| Tension stiffens, compression softens, linear in the resultants | `element/shell4.rs` |
| Rigid translation is force-free, elastic and geometric | `element/shell4.rs` |
| Clockwise listing, degenerate area, bad thickness, bad Poisson ratio rejected | `element/shell4.rs` |
| Refined mesh converges to the Navier deflection | `tests/plate.rs` |
| Gauss rule integrates polynomials exactly | `element/iga_patch.rs` |
| Patch membrane, plate moments and Kirchhoff limit | `element/iga_patch.rs` |
| Lumped mass integrates the basis across an interior knot | `element/iga_patch.rs` |
| Patch axes on an out-of-plane patch, rigid motion force-free | `element/iga_patch.rs` |
| Wrong control-point count rejected | `element/iga_patch.rs` |
| Quadratic patch reproduces the Navier deflection | `tests/iga_element.rs` |
| Compressed strip reaches the Euler load | `tests/iga_buckling.rs` |
| Constant strain crosses a two-patch seam; rigid rotation balances across a fold | `tests/iga_multipatch.rs` |
| Basis partition of unity and derivative sums | `spline/patch.rs`, `spline/space.rs` |

## Units

| Quantity | Unit |
|---|---|
| Coordinate, length | m |
| Thickness | m |
| `E`, `G` | kN/m² |
| Membrane resultant | kN/m |
| Bending moment per unit width | kN·m/m |
| Transverse shear per unit width | kN/m |
| Pressure | kN/m² |
| Mass | t |

Stiffness entries follow from these: kN/m for a translation, kN·m for a rotation,
and kN·m/m for the rotational block of a shell, which is why a shell's rotational
diagonal and translational diagonal differ by orders of magnitude in a thin
element. That is expected and is not a conditioning bug in the assembly.
