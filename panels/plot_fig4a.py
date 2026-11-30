#!/usr/bin/env python3
"""Generate Figure 4a: genome-wide RNA secondary structure map."""
from __future__ import annotations

import os
from pathlib import Path

import fig4_common as c


def main() -> None:
    outdir = Path(os.environ.get("EBOV_OUTPUT_DIR", "outputs/Fig4a"))
    panel = c.build_fig4a()
    c.save_fig4a(panel, outdir, stem="fig_ebov_fig4a")


if __name__ == "__main__":
    main()
