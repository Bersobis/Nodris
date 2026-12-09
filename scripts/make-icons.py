"""Keep the light icons in step with the dark ones.

The dark SVG in `crates/nodris-desktop/ui/icons/` is the source of a shape.
Draw or edit it in any vector tool: it is a plain 20 by 20 SVG in the stone
palette. This script does three jobs and nothing else:

    python3 scripts/make-icons.py           write the light (_on) files
    python3 scripts/make-icons.py --check   fail if a light file is stale
    python3 scripts/make-icons.py --sheet   write target/icons.html to review

A light file is the same drawing with the five palette colours swapped, so a
shape is written once, by hand. The shell names the light files it needs in
`app.slint`; the script reads that list, so it writes no unused file and a
clean checkout still gets the full set.
"""

import argparse
import html
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parent.parent
UI = ROOT / "crates" / "nodris-desktop" / "ui"
ICONS = UI / "icons"
SHELL = UI / "app.slint"

# The five tones of the icon palette, from the stone plate to the dark capsule.
# They follow `theme.slint`, so an icon and the shell never disagree about what
# orange and mint mean.
SWAP = {
    "#28363C": "#E6ECEF",  # ink, on stone -> text-light, on the dark
    "#E56B38": "#F2854B",  # accent-dark -> accent
    "#2D9E63": "#3CC47C",  # solver, dark enough for stone -> run-green
    "#6E7B82": "#A9B8BE",  # mid face
    "#96A2A8": "#C9D4D9",  # soft face
}

COLOUR = re.compile(r"#[0-9A-Fa-f]{6}")


def read_source(path: pathlib.Path) -> str:
    """Read one dark icon and hold it to the rules of the set."""
    text = path.read_text(encoding="utf-8")
    if 'viewBox="0 0 20 20"' not in text:
        raise SystemExit(f"{path.name}: the grid must be 20 by 20")
    widths = set(re.findall(r'stroke-width="([0-9.]+)"', text))
    if not widths <= {"1.5", "1"}:
        raise SystemExit(f"{path.name}: stroke width {sorted(widths)} is not 1.5 or 1")
    return text


def light(name: str, dark: str) -> str:
    """Swap the palette of one dark icon. A colour outside the palette stops."""

    def swap(match: re.Match) -> str:
        value = match.group(0).upper()
        if value not in SWAP:
            raise SystemExit(f"{name}: colour {value} is not in the icon palette")
        return SWAP[value]

    return COLOUR.sub(swap, dark)


def wanted() -> set:
    """The light icons the shell asks for. Its source is the only truth."""
    names = set(re.findall(r"icons/([a-z-]+)_on\.svg", SHELL.read_text(encoding="utf-8")))
    if not names:
        raise SystemExit(f"no _on.svg name in {SHELL.name}")
    return names


def inline(svg: str, size: int) -> str:
    """Put one icon in the page at a given size, so the sheet needs no files."""
    return svg.replace('width="20" height="20"', f'width="{size}" height="{size}"', 1)


def write_sheet(names: list) -> None:
    """One page with every icon at 20 and 40 px on both plates, to review."""
    rows = []
    for name in names:
        dark = (ICONS / f"{name}.svg").read_text(encoding="utf-8")
        lit_path = ICONS / f"{name}_on.svg"
        lit = lit_path.read_text(encoding="utf-8") if lit_path.exists() else ""
        light_cells = (
            f'<td class="plate">{inline(lit, 20)}</td>'
            f'<td class="plate">{inline(lit, 40)}</td>'
            if lit
            else '<td class="plate"></td><td class="plate"></td>'
        )
        rows.append(
            f'<tr><td class="name">{html.escape(name)}</td>'
            f"<td>{inline(dark, 20)}</td><td>{inline(dark, 40)}</td>"
            f"{light_cells}</tr>"
        )

    page = f"""<!doctype html>
<meta charset="utf-8">
<title>Nodris icons</title>
<style>
body {{ background:#CECECA; color:#28363C; font:12px "Segoe UI", sans-serif; margin:24px; }}
h1 {{ font-size:14px; font-weight:600; margin:0 0 4px; }}
p {{ margin:0 0 16px; color:#42525A; }}
table {{ border-collapse:collapse; }}
th {{ text-align:left; font-weight:600; padding:6px 10px; border-bottom:1px solid #9A9E9A; }}
td {{ padding:6px 10px; border-bottom:1px solid #9A9E9A; text-align:center; }}
td.name {{ text-align:left; font-family:Consolas, monospace; }}
td.plate {{ background:#26353B; }}
</style>
<h1>Nodris icons</h1>
<p>The dark file is the source. The light file is derived from it. Both are shown at 20 and 40 px.</p>
<table>
<tr><th>Name</th><th>Stone 20</th><th>Stone 40</th><th>Capsule 20</th><th>Capsule 40</th></tr>
{chr(10).join(rows)}
</table>
"""
    out = ROOT / "target" / "icons.html"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page, encoding="utf-8")
    print(f"wrote {out.relative_to(ROOT)} with {len(names)} icons")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="report stale files, write nothing")
    parser.add_argument("--sheet", action="store_true", help="write target/icons.html")
    args = parser.parse_args()

    sources = {p.stem: p for p in ICONS.glob("*.svg") if not p.stem.endswith("_on")}
    names = wanted()

    missing = sorted(names - set(sources))
    if missing:
        raise SystemExit(f"app.slint asks for light icons with no dark source: {missing}")

    stale = []
    for name in sorted(names):
        text = light(name, read_source(sources[name]))
        path = ICONS / f"{name}_on.svg"
        if path.exists() and path.read_text(encoding="utf-8") == text:
            continue
        stale.append(name)
        if not args.check:
            path.write_text(text, encoding="utf-8")

    extra = sorted(p.stem[: -len("_on")] for p in ICONS.glob("*_on.svg"))
    extra = [name for name in extra if name not in names]
    if extra and not args.check:
        for name in extra:
            (ICONS / f"{name}_on.svg").unlink()

    if args.check:
        if stale or extra:
            print("light icons are stale:", ", ".join(stale + extra))
            return 1
        print(f"{len(names)} light icons match their source")
        return 0

    print(f"wrote {len(stale)} light icons, removed {len(extra)}")
    if args.sheet:
        write_sheet(sorted(sources))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
