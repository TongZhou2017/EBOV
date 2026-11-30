#!/usr/bin/env python3
"""Generate Figure 6b: RNA secondary-structure cartoons.

The PDF is converted from the vector SVG. save_panel() would embed a raster.
"""
from __future__ import annotations

import shutil
import subprocess
import sys

import fig6_common as c


def _cairosvg() -> list[str]:
    found = shutil.which("cairosvg")
    if found:
        return [found]
    return [sys.executable, "-m", "cairosvg"]


def main() -> None:
    svg = c.CELL_DATA / "ss_fig6b" / "fig_ebov_fig6b.svg"
    if not svg.is_file():
        raise SystemExit(f"missing vector source {svg}")
    cairosvg = _cairosvg()
    c.OUT_DIR.mkdir(parents=True, exist_ok=True)
    pdf = c.OUT_DIR / "fig_ebov_fig6b.pdf"
    png = c.OUT_DIR / "fig_ebov_fig6b.png"
    subprocess.check_call([*cairosvg, "-f", "pdf", "-o", str(pdf), str(svg)])
    subprocess.check_call([*cairosvg, "-f", "png", "-d", "200", "-o", str(png), str(svg)])
    print(f"wrote {pdf} (vector) and {png}")


if __name__ == "__main__":
    main()
