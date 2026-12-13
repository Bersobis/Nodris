# Nodris

Nodris is a structural analysis program for frames, trusses, shells and
isogeometric patches. It is a rebuild of my first vibe-coded attempt called
Stodola. The work is split into phases, and ids such as `P0-02` label them.


## Status

The kernel and the document reader work. The command line tool works.
The desktop window starts, but it does not run an analysis yet.

The kernel solves models. It holds frame, truss, shell and isogeometric
patch elements. It assembles one stiffness matrix and one load vector, then
solves them with a banded or a sparse direct solver. The sparse solver orders
equations by minimum degree or by nested dissection. The solver splits a
system into connected parts and solves each part alone. A part with no
support fails and names its joints. The kernel also gives a first order
report, modal and buckling modes, a P-Delta result, an envelope of results
and a design check.

The document reader reads schema v1 in strict and in permissive mode. It
migrates a v0 document and keeps fields it does not know. CSV import and
export, diff and fingerprint commands exist.

The command line tool runs seven commands: `modeling`, `design-check`,
`migrate`, `fingerprint`, `diff`, `export-csv` and `import-csv`. Run it with
`--help` for the full list.

The desktop window exists. It shows the ribbon, the model browser and typed
commands. It does not run an analysis yet. Its Run button says so in the
status bar. The shell tests check its `--headless` output, not the window.

500 tests pass with `cargo test --workspace`. The kernel uses no external
crates. The IO crate uses `serde_json` to parse documents.

The CI gate on GitHub Actions is red at the moment. It fails on the Linux
runner while the desktop crate builds. The same gate is green on this
machine.

## Layout

| Path | Contents |
|---|---|
| `crates/nodris-core` | numerical kernel, model schema, elements, analysis |
| `crates/nodris-cli` | scriptable command line tool |
| `crates/nodris-app` | command line state and sketch for the desktop |
| `crates/nodris-desktop` | the native window |
| `docs/SOLVER-GUARANTEES.md` | what the solver promises and where it stops |
| [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) | layering, crate boundaries and the reasons for them |
| [docs/NUMERICAL-KERNEL-ELEMENT-INTENT.md](docs/NUMERICAL-KERNEL-ELEMENT-INTENT.md) | degrees of freedom, local axes and sign conventions of an element |
| [docs/SHELL_ELEMENT.md](docs/SHELL_ELEMENT.md) | shell and isogeometric patch: axes, shear field, geometric stiffness, limits |
| [CONTRIBUTING.md](CONTRIBUTING.md) | commit and review conventions |

## Building

```
cargo check --workspace
cargo test --workspace
```

The compiler version is pinned in `rust-toolchain.toml`. The kernel uses no
external crates and the IO crate uses `serde_json` to parse documents.

## Previewing the desktop UI

The window is Slint only, so it opens without a Rust build. Install the viewer
once:

```
cargo install slint-viewer --locked
```

Then run one of these:

```
bash scripts/preview-ui.sh          # a window that reloads on every save
bash scripts/preview-ui.sh shot     # write target/ui-preview.png and exit
bash scripts/preview-ui.sh check    # compile the .slint files only
```

The viewer compiles the `.slint` files in about a second, so a layout change is
visible before `cargo build` finishes. The words the window normally receives
from Rust come from `crates/nodris-desktop/ui/preview-data.json`.

## Rules

The command line and the viewport depend on `nodris-core`. Nothing in
`nodris-core` refers back to either of them.

Inside the kernel, coordinates and forces use one unit system. Section
properties are stored in the units of the table they came from and converted
when they enter the analysis.

[docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) has the layer diagram and the crate
list.

## Licence

MIT. See [LICENSE](LICENSE).
