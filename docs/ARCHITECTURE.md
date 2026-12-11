# Architecture

This document describes the code that exists in this repository. It names the
crates, the modules inside each crate, the functions that join them, and the
contracts that must stay true when one of them changes. It does not describe
planned work. The plan that orders that work is
`NODRIS-DEVELOPMENT-PLAN.md` at the workspace root.

Read the sections in order on the first pass. Section 16 is the summary of the
whole call chain, and sections 17 to 19 are what a contributor needs when the
first read is done.

## 1. Layers

A model goes through six steps before a person sees a number:

```text
  document (JSON)
        |
        v
     model        nodes, members, areas, patches, supports, cases, combinations
        |
        v
   element set    one element object per member and per area
        |
        v
   equation map   one number per free degree of freedom
        |
        v
    assembly      one sparse stiffness matrix and one load vector
        |
        v
     solve        displacements, then element forces and reactions
        |
        v
    results       node, member and shell results, with a provenance tag
        |
        v
  report, table, CSV, window
```

Each arrow is a function call with a typed input and a typed output. No arrow
skips a step. A result cannot be produced from a model without an element set,
and an element set cannot be produced without a model. This is why a wrong
number always has a place to look: the model, the element, the equation map,
the matrix, the solve, or the result recovery.

## 2. Crates

The workspace has five crates.

| Crate | Produces | Depends on | Role |
|---|---|---|---|
| `nodris-core` | library `nodris_core` | nothing but the standard library | The numerical kernel, the model, the elements, the analysis and the design contract. |
| `nodris-io` | library `nodris_io` | `nodris-core`, `serde_json` | The versioned document format, the schema check, migration, CSV, diff and fingerprints. |
| `nodris-app` | library `nodris_app` | nothing | Command state, prompts, point parsing and a small sketch model for the desktop. |
| `nodris-cli` | binary `nodris` | `nodris-core`, `nodris-io` | The scriptable front end. |
| `nodris-desktop` | binary `nodris-desktop` | `nodris-app`, `slint` | The native window. |

Three facts about this table decide most of the design.

First, `nodris-core` has no dependency at all. The kernel is the crate every
other crate reads, so it cannot read them back. A module in the kernel that
imports a file format, a command line or a window type breaks the rule.

Second, `nodris-app` has no dependency either, not even on the kernel. It holds
its own small sketch of points and members. That keeps the command line
testable without a model, and it is also why the window cannot yet analyse what
a user draws.

Third, `nodris-desktop` does not link the kernel today. The window sends text
to `nodris-app` and draws a shell. Its Run analysis action reports that the
solver is not connected. `docs/ARCHITECTURE.md` says so here so that no reader
assumes a desktop result exists.

The plan names a `nodris-scene` crate for a renderer-neutral scene. It does not
exist yet. No directory and no dependency entry exist for it.

```text
  nodris-desktop ──► nodris-app

  nodris-cli ──► nodris-io ──► nodris-core
```

## 3. Modules in the kernel

`nodris-core/src/lib.rs` declares eleven modules. The order below is the order
in which a reader should meet them, because each one uses the ones above it.

| Module | Owns | Main types and functions |
|---|---|---|
| `math` | vectors, matrices, sparse and banded storage, index renumbering, tolerances | `Vec3`, `Mat3`, `SparseMatrix`, `SparseLdlt`, `BandedMatrix`, `Factored`, `renumber`, `Real`, `SolveError` |
| `units` | the one boundary between table units and analysis units | `MM`, `KN`, `MPA`, `MPA_TO_KN_M2` |
| `model` | the entities a user enters, with typed ids, and their validation | `Model`, `ModelIndex`, `Node`, `Member`, `Area`, `Section`, `Material`, `Support`, `LoadCase`, `Combination`, `ModelError` |
| `element` | the formulation contract and four formulations | `Element`, `FrameElement`, `TrussElement`, `ShellElement`, `IgaPatchElement`, `node_dofs`, `InitialStress`, `ShellForces` |
| `spline` | B-spline spaces and tensor-product patch geometry | `BSplineSpace`, `BSplinePatch`, `PatchBasis` |
| `tie` | the mortar projection across a non-matching seam | `mortar_rows`, `TieError` |
| `analysis` | the element set, the equation map, assembly, solve, loads, results and the four methods | `ElementSet`, `EquationMap`, `LoadPlan`, `solve`, `reactions`, `AnalysisReport`, `p_delta`, `analyze_buckling`, `natural_modes`, `Provenance` |
| `modeling` | the generator document that sits beside a model | `ModelingDocument`, `expand`, `Model::apply_modeling`, `validate_issues` |
| `section` | the rolled-section catalogue | `Family`, `hollow_properties`, catalogue lookups |
| `steel` | EN 1993-1-1 classification and resistance | `FlexuralCheck`, `LtbCheck`, `InteractionCheck`, `PartialFactors` |
| `design` | what a design report may claim, and its basis | `DesignBasis`, `DesignReport`, `buckling_factor` |

## 4. The model module

`model` is the only module that knows what a user entered. A `Model` owns
vectors of nodes, members, areas, patches, materials, sections, supports, load
cases and combinations. Every id is a newtype over `u32`, so a `NodeId` cannot
be passed where a `MemberId` is expected.

Two functions shape everything that follows.

`Model::add_node`, `add_member` and the other add functions check their input
and return a `ModelError`. A member that names a missing node, a section with a
negative area and a support on a missing node are refused at the point of
entry, not later inside a matrix.

`Model::index` builds a `ModelIndex`, a view that answers "which section has
this id" in one lookup. The index is built from the model and not stored in it,
so it cannot go stale. The modeling layer and the element set both use it.

The model module also defines validation output: `ValidationIssue`,
`Severity` and `ObjectRef`. A validation issue names an object and a severity
and carries a message. It does not repair anything.

## 5. The math module

`math` holds the only arithmetic the kernel does not take from the standard
library.

`Vec3` and `Mat3` are fixed-size, `Copy` and allocation-free, because element
assembly runs them in inner loops. `BandedMatrix` owns one vector of
coefficients and is the only allocating type here. `Factored` is the result of
a factorisation and can be solved against many right-hand sides, which is what
the modal and P-Delta paths need.

`renumber` and the `OldIndex` and `NewIndex` types exist for one reason: the
equation numbering changes when a degree of freedom is removed, and a result
must be mapped back to the model afterwards.

`Real` is `f64`. It is one name so the type can be reviewed in one place, and
`math::tolerance` holds the tolerances that the solver and the tests share.

`SolveError` is the typed failure of the solver: a singular pivot, a
non-positive-definite system, a non-finite input. The module does not return
`NaN` as a signal.

## 6. The element module

`element` is the contract between a formulation and everything downstream. The
trait is small on purpose:

```text
trait Element
    dofs()                 global numbers of the local degrees of freedom
    stiffness()            global stiffness, row-major
    axes()                 direction cosines of the local axes
    equivalent_load(q)     consistent nodal load for a member load
    end_forces(d, q)       local end forces for a displacement vector
    length()               member length in metres
    lumped_mass()          nodal mass in tonnes
    geometric_stiffness()  optional initial-stress matrix
    resultants(d)          optional shell resultants
```

Everything downstream reads these methods and never matches on the
formulation. That is what allows four formulations to share one assembly loop.

Every node has six degrees of freedom in a fixed order: translation X, Y, Z,
then rotation about X, Y, Z. `node_dofs` and `member_dofs` are the only
functions that turn an index into those numbers, so the order is stated once.

The four formulations are `frame3d`, `truss3d`, `shell4` and `iga_patch`.
`frame3d` also owns the local axis convention and the global transformation
that the truss and the shell use. `element::member_lumped_mass` is shared by
the frame and the truss, so both use one mass rule.

`InitialStress` carries the axial force for a member and the membrane
resultants for a shell in one value. That lets a single trait method serve
both, and it is why the geometric stiffness of a frame and of a patch can be
assembled by the same function.

The formulation limits are written down in
`docs/NUMERICAL-KERNEL-ELEMENT-INTENT.md` and `docs/SHELL_ELEMENT.md`. This
document does not repeat them.

## 7. The spline module

`spline` gives the isogeometric element its geometry. A `BSplineSpace` owns one
direction's knot vector and basis. A `BSplinePatch` combines two spaces with a
control net. Knot vectors are open, indices are zero-based, and a patch with
weights evaluates the rational NURBS basis.

`IgaPatchElement` in `element` reads these types. `spline` knows nothing about
elements, stiffness or assembly, so a patch can be evaluated and tested on its
own.

## 8. The analysis module

`analysis` is the largest module and the one that joins everything. It has two
stages, and the order matters.

**Stage one builds the numbering.** `ElementSet::build` reads the model,
creates one element object per member and per area, and assigns each one its
global degree-of-freedom numbers through `EquationMap`. `ElementSet` is the
only place that turns a model into elements. `EquationMap` is the only place
that turns a global degree of freedom into an equation number.

`ElementSet::apply_supports` then narrows the map. Restrained degrees of
freedom stop being unknowns. A free degree of freedom with a zero diagonal is
deactivated, which is how a truss rotation and a drilling rotation leave the
system without a penalty. `TieRows` holds the master-slave table of a tie, and
`ElementSet::expansion` sends a tied degree of freedom's stiffness to its
masters. Loads, reactions and ties all read this one map, so a restraint
removed in one place cannot return in another.

**Stage two builds and solves the system.** `assemble_stiffness` adds every
element matrix into one `StiffnessMatrix` over the equation numbers, allocated
at the bandwidth that `bandwidth_of` and `ElementSet::bandwidth` predict.
`solve` factors that matrix and answers the reduced system. `internal_forces`
reads the elements forward to recover element forces. `reactions` reads the
same elements backwards, with the applied load, to find what each support
carried. `add_geometric` and `assemble_geometric` build the second matrix that
a second-order or buckling question needs.

`LoadPlan::build(model, combination)` builds the load side. It expands one
combination into nodal, member, area and patch loads, keyed by the object that
carries them, and keeps the user's applied nodal loads apart from the
equivalent ones that come from distributed loads. `LoadPlan::right_hand_side`
then writes that plan over the equation numbers. Reaction recovery needs the
difference between applied and equivalent loads to subtract each one exactly
once.

`AnalysisReport::assemble(model, combination)` is the one function that runs
the whole linear path. It builds the element set, applies the supports, builds
the load plan, assembles, solves, recovers results, classifies diagnostics and
attaches a `Provenance`. A caller that wants a linear answer calls one
function.

Three more entry points answer different questions and reuse the same parts:
`p_delta` iterates on the geometric stiffness, `analyze_buckling` solves the
eigenvalue problem of the geometric matrix against the elastic one, and
`natural_modes` solves the mass and stiffness eigenproblem. Each returns its
own report type and its own `Method`. `Method` has four variants and `ALL`
lists them in the order a picker should show them.

`provenance` carries the method, the mode count, and a non-cryptographic
fingerprint of the model and of the answer. It travels with the result, so a
table, a CSV column and a saved file can all say how a number was made.

`diagnostic::classify` turns a model and its `SolveStats` into diagnostics. A
model problem and a solver warning stay separate classes.

`envelope` holds one policy for combining combinations, with `governing` as the
selection function. `report`, `buckling`, `p_delta` and `modal` all return
types that serialise, so the IO layer and the CLI can print them without
importing the solver.

## 9. Ties

`tie::mortar_rows` builds the projection rows for a seam whose two sides do not
match. The analysis module owns the table that holds them and the expansion
that applies them. The split is deliberate: the projection is a numerical
question about two bases, and the assembly is a bookkeeping question about one
matrix.

## 10. The modeling layer

`modeling` is a generator, not a second model. A `ModelingDocument` holds
grids, stories, column and bracing generators, and area generators. It holds no
nodes, no members and no results.

`expand` reads the document and adds nodes, members and areas to a `Model`
through the same `add_*` functions a user edit calls, so a generated object
passes the same validation. `Model::apply_modeling` clears everything at or
above `DERIVED_ID_BASE` (10,000,000) and then expands, which makes a repeated
expansion produce the same model. A user object that depends on a generated
node is refused rather than orphaned.

`modeling::validate` answers a different question from `expand`: what a
document cannot produce. `validate_issues`, `is_blocking` and `orphans` report
those problems for the CLI and for the diagnostics dock.

`modeling::commands` interprets the CASE, COMBO, MATDEF and SECDEF grammar
through `apply_case`, `apply_material`, `apply_section`, which turn text into
model edits.

## 11. Design, section and steel

These three modules exist so that a design number cannot pretend to be an
analysis number.

`steel` implements EN 1993-1-1 classification and resistance on plate geometry,
not on `model::Section`, because a section record holds area and inertias and
not the widths and thicknesses the limits are written in. Partial factors are
passed in, never assumed.

`section` is the catalogue. A name such as `IPE 300` resolves to one shape
every time. Rolled family properties are quoted from the mill table, and hollow
properties are computed by `hollow_properties`.

`design` owns the claim. `DesignBasis` is either `Indicative` or
`CodeCompliance`, every check carries its clause or the absence of one, and
`buckling_factor` reports an elastic eigenvalue as indicative. The CLI uses
this module to print a design report that says what it is not.

## 12. IO

`nodris-io` is the only crate that knows the file format. Its modules split by
job.

- `json` parses text into a value. It is a small parser with no dependency
  beyond `serde_json` for writing.
- `model_json` and `modeling_json` map between the value tree and the kernel
  types.
- `schema` checks a document against `schema/model-v1.schema.json`, in strict
  or permissive mode.
- `interchange` is the one public door: `read_model_document`,
  `write_model_document`, `document_to_value` and `migrate_model_text`.
  `ModelDocument` carries the model, `schemaVersion`, an optional modeling
  block and the root fields this build does not know.
- `compare` reports the objects that differ between two models.
- `csv` exports and imports the model tables.
- `fingerprint` hashes a model document, a result vector or a text.

Strict import is for fixtures and review. Permissive import keeps root fields
this build does not know and records each deviation as an import note, so an
older build cannot silently drop a newer field.

## 13. The application layer, the CLI and the desktop

`nodris-app` owns interaction, not geometry. `CommandLine` holds the active
command and its step. `CommandSpec` names a command, its alias and its steps.
`point::parse` reads `x,y,z` or `@dx,dy,dz`. `sketch::Sketch` holds joints and
members for the window. The window sends text and picked points and keeps no
state machine of its own, so the same loop runs in a test, in the headless
shell and under the window.

`nodris-cli` is a dispatcher over the library. It has seven commands:
`modeling`, `design-check`, `migrate`, `fingerprint`, `diff`, `export-csv` and
`import-csv`. Each command parses its own arguments, calls the library and
returns an exit code: 0 for success, 1 for a blocking model or a difference,
2 for a command that could not run. The binary prints data on standard output
and errors on standard error, so a script can read one and ignore the other.

`nodris-desktop` builds the window from `ui/app.slint`. It holds the ribbon
tabs, the model browser rows and the demo load cases as data. It calls
`nodris_app::CommandLine` for typed input and reports in the status bar. The
kernel is not linked into this binary yet, so no analysis runs in the window.
`--headless` prints the shell vocabulary and exits without a window, which is
what a build machine checks.

## 14. How the modules and functions relate

The kernel is a chain of narrow contracts rather than a set of services that
call each other. `math` supplies values and storage with no knowledge of
structures. `model` describes what a user entered and refuses what it cannot
describe, using `math` for lengths and angles. `element` reads `model` and
`math` and answers one question: for these nodes, this section and this
material, what is the local stiffness, the mass and the load vector. `spline`
supplies geometry to one element and to nothing else. `analysis` is the only
module that reads all elements together: it converts the model to elements,
numbers their degrees of freedom once, assembles them once, and then answers
every question that needs the whole system. `tie` sits beside assembly because
producing a seam row and applying a seam row are two different jobs. `modeling`
writes into `model` through the same functions a user edit uses, so a generated
object is validated exactly like a drawn one. `design`, `section` and `steel`
read results and geometry and never write to the solver. `nodris-io` reads and
writes `ModelDocument` and never calls the solver, which is why a document can
be checked without running an analysis.

The function chain for one linear analysis shows the same relation in the order
it happens:

1. `read_model_document` returns a `Model`. No other function has read the
   file.
2. `AnalysisReport::assemble` is called with the model and one
   `CombinationId`.
3. `ElementSet::build` asks `model.index()` for each referenced section and
   material and calls `node_dofs` for each node. It now holds one element per
   member and per area, each with its global degree-of-freedom numbers.
4. `ElementSet::apply_supports` reads the supports and narrows `EquationMap`.
   A tie fills `TieRows`, and `ElementSet::expansion` applies it.
5. `LoadPlan::build` reads the same combination and keys each load by object.
   `LoadPlan::right_hand_side` then writes it over the same numbering, using
   each element's `equivalent_load`.
6. `assemble_stiffness` reads each element's `stiffness()` and adds it at the
   numbers from step 3.
7. `solve` factors the `StiffnessMatrix` and returns displacements in global
   numbering.
8. `internal_forces` calls `end_forces` on each element, and `reactions` adds
   the applied load back to the internal force at each restrained degree of
   freedom.
9. `report` builds `NodeResult`, `MemberResult` and `ShellResult`, and
   `Provenance::for_method` tags the whole answer.
10. `diagnostic::classify` adds model problems and solver warnings, and
    `envelope::governing` later picks one combination out of many.

The second-order path replaces steps 5 to 7 with an iteration: `p_delta` solves
once, calls `internal_forces` to get each element's `InitialStress`, calls
`add_geometric`, and solves again until the change is below tolerance. The
buckling path calls `assemble_geometric` and solves the eigenvalue problem. The
modal path calls `lumped_mass` and solves the mass and stiffness eigenproblem.
All three reuse the element set, the equation map and the stiffness matrix,
which is why a change to the degree-of-freedom layout is a change to every
method at once.

## 15. Contracts that cross a boundary

| Contract | Owner | Who reads it |
|---|---|---|
| six degrees of freedom per node, in fixed order | `element::node_dofs` | every formulation, `EquationMap`, results |
| `Element` trait | `element::Element` | `assemble_stiffness`, `internal_forces`, `LoadPlan` |
| one degree of freedom to one equation number | `analysis::EquationMap` | assembly, loads, ties, reactions |
| analysis units: kN, m, kN/m², mass in tonnes | `units` | model input, element matrices, results |
| typed ids | `model` newtypes | every layer that refers to an object |
| typed errors instead of `NaN` | each module | callers and the CLI exit code |
| method tag on every result | `analysis::Provenance` | report, CSV, window |
| `schemaVersion` and root fields | `nodris-io::ModelDocument` | reader, writer, migration |
| design basis | `design::DesignBasis` | design report and CLI |

## 16. Where to change what

| Task | Modules to change |
|---|---|
| a new element formulation | `element` (new file, implement `Element`), `analysis::ElementSet::build` |
| a new load type | `model`, `analysis::loads`, IO mapping and schema |
| a new analysis method | `analysis` (new module), `provenance::Method`, `report` |
| a new model object | `model`, IO mapping, schema, validation |
| a new generated object | `modeling`, IO mapping, `validate_issues` |
| a new CLI command | `nodris-cli::main`, plus the library function it calls |
| a new interaction command | `nodris-app::command`, plus the step list |
| a new window panel | `ui/app.slint` and its Rust handler in `nodris-desktop` |
| a new document field | `nodris-io` and the schema, with a migration fixture |

## 17. What the code does not cover yet

The following gaps are real and are not hidden behind a default. Each one has a
step in the plan.

- No derived shell mesh. One area becomes one shell element, so a refinement
  does not change a result (P4-09).
- No openings, mesh controls or spline adaptivity (P4-10, P4-11).
- No springs of any kind, so a flexible support cannot be modelled (P2-15,
  P5-13).
- No stiffness modifiers, offsets, releases or joint constraints in the model
  (P2-11 to P2-13, P4-12).
- No case type in the document, so no runner decides a method (P2-16, P7-13).
- No response spectrum, P-Delta in the report path is a separate entry point,
  and no transient or nonlinear path exists (P7-10, P14, P18, P19).
- The desktop does not link the kernel, so the window shows a shell and no
  analysis (P12-12).
- `nodris-app` holds its own sketch model, so a command does not yet edit a
  `nodris_core::Model`.

A capability table that named any of these as supported would be wrong. The
release ladder in the plan is where a claim and its evidence must meet.

## 18. Measurement

No timing is recorded in this document, because no benchmark has been run and
written down. Do not add a number here from a single local run.

The plan puts the measurement in one place: P13-02 records convergence and cost
as JSON, including nonzeros in the factor, fill-in ratio and iteration counts,
and P12-14 records scene rebuild counts. Until those steps exist, a performance
claim in this repository has no evidence behind it.
