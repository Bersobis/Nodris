#!/usr/bin/env bash
# Show the Slint UI without building the Rust binary.
#
# The viewer compiles only the .slint files, which takes about a second, so a
# layout change is visible before `cargo build` has finished. The words the
# window normally receives from Rust come from preview-data.json instead.
#
#     bash scripts/preview-ui.sh          # open a window, reload on every save
#     bash scripts/preview-ui.sh shot     # write target/ui-preview.png and exit
#     bash scripts/preview-ui.sh check    # compile the .slint files, then exit
#
# Set SLINT_SCALE_FACTOR to render at another scale (1 by default).
set -euo pipefail

cd "$(dirname "$0")/.."

UI=crates/nodris-desktop/ui/app.slint
DATA=crates/nodris-desktop/ui/preview-data.json
OUT=${OUT:-target/ui-preview.png}
VIEWER=${SLINT_VIEWER:-slint-viewer}

if ! command -v "$VIEWER" >/dev/null 2>&1; then
    echo "slint-viewer is not installed. Install it once with:" >&2
    echo "    cargo install slint-viewer --locked" >&2
    exit 1
fi

case "${1:-live}" in
    live)
        exec "$VIEWER" --auto-reload --component AppWindow --load-data "$DATA" "$UI"
        ;;
    shot)
        mkdir -p "$(dirname "$OUT")"
        "$VIEWER" --component AppWindow --load-data "$DATA" --screenshot "$OUT" "$UI"
        echo "wrote $OUT"
        ;;
    check)
        "$VIEWER" --check "$UI"
        ;;
    *)
        echo "usage: bash scripts/preview-ui.sh [live|shot|check]" >&2
        exit 2
        ;;
esac
