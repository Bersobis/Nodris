# Nodris

Nodris is a structural analysis program for frames, trusses, shells and
isogeometric patches. It is a rebuild of my first vibe-coded attempt called
Stodola. The work is split into phases, and ids such as `P0-02` label them.


## Status

The kernel and the model document reader exist so far. The kernel has no
elements and no user interface, so the project compiles but cannot analyse a
model yet.

## Layout

| Path | Contents |
|---|---|
| `crates/nodris-core` | numerical kernel, model schema, elements, analysis |
| `crates/nodris-io` | versioned model documents, strict and permissive import |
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
plan.

## Licence

MIT. See [LICENSE](LICENSE).
