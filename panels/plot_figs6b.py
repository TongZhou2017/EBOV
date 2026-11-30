#!/usr/bin/env python3
"""Generate Figure S6b: raw fluorescence bar chart."""
from __future__ import annotations

import figs6_common as c


def main() -> None:
    df = c.load_fluorescence()
    panel = c.plot_fluorescence(df)
    c.save_panel(panel, "fig_ebov_figs6b")


if __name__ == "__main__":
    main()
