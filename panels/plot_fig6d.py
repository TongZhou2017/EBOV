#!/usr/bin/env python3
"""Generate Figure 6d: small-molecule antiviral bar chart.

Styled to match Fig. 6c (fonts, spines, bar width). No title, no dashed ref line.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import rcParams

import fig6_common as c

BLACK = "#1A1A1A"


def _x_abbrev() -> dict[str, str]:
    path = c.CELL_DATA / "Fig6d_abbrev.tsv"
    if not path.is_file():
        return {}
    table = pd.read_csv(path, sep="\t")
    if "sample_id" not in table.columns or "label" not in table.columns:
        return {}
    return dict(zip(table["sample_id"].astype(str), table["label"].astype(str)))


def draw_bar(ax, summ, ref_sample: str) -> None:
    x = np.arange(len(summ))
    cols = [c.CLASS_COLORS.get(row["class"], "#2F6DB3") for _, row in summ.iterrows()]
    ax.bar(x, summ["percent"], color=cols, width=0.68, zorder=2, edgecolor="none")
    for index, row in summ.iterrows():
        y0 = float(row["percent"])
        y1 = y0 + float(row["percent_sd"])
        ax.plot([index, index], [y0, y1], color="black", lw=0.7, zorder=3, solid_capstyle="butt")
        ax.plot([index - 0.19, index + 0.19], [y1, y1], color="black", lw=0.7, zorder=3)
        if row["sample_id"] == ref_sample:
            continue
        star = c.star_label(float(row["pval"]))
        ax.text(
            index,
            min(y1 + 4.5, 140),
            star,
            ha="center",
            va="bottom",
            fontsize=6.0,
            fontweight="normal",
            color=BLACK,
        )
    # Same ylim as Fig. 6c so the 100 tick aligns when x-axes are pinned.
    ax.set_ylim(0, 148)
    ax.set_yticks([0, 50, 100])
    # Two lines so the full label survives the narrower Fig. 6d width.
    ax.set_ylabel("Percent infection\nrelative to control", fontsize=7.5, color=BLACK)
    ax.set_xlabel("")
    ax.tick_params(axis="y", labelsize=7, length=3.2, width=0.7, colors=BLACK)
    ax.tick_params(axis="x", labelsize=6.2, length=3.2, width=0.7, colors=BLACK)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.7)
        ax.spines[side].set_color("black")
    ax.axhline(0, color="#888888", lw=0.55, zorder=1)
    ax.set_xticks(x)
    ax.set_xticklabels(summ["x_label"], rotation=45, ha="right", fontsize=6.2)


def main() -> None:
    rcParams["font.family"] = "Arial"
    rcParams["pdf.fonttype"] = 42
    rcParams["ps.fonttype"] = 42

    wells = c.load_wells()
    mst_wells = wells[wells["panel"] == "MST"]
    mst_summ = c.summarise(mst_wells)
    ref_sample = c.ref_sample_id(mst_wells, "is_ref")
    mst_pct = c.as_percent_of(mst_summ, ref_sample)
    mst_pct["pval"] = mst_pct["sample_id"].apply(
        lambda s: c.student_t_test(mst_wells, s, ref_sample)
    )
    mst_pct["x_label"] = mst_pct["sample_id"].map(_x_abbrev()).fillna(mst_pct["x_label"])

    # Same height/top margin as Fig. 6c; leftover top white space stands in for legend.
    fig, ax = plt.subplots(figsize=(58 / 25.4, 58 / 25.4), dpi=300)
    draw_bar(ax, mst_pct, ref_sample)
    fig.subplots_adjust(left=0.26, right=0.98, top=0.90, bottom=0.28)

    c.OUT_DIR.mkdir(parents=True, exist_ok=True)
    stem = Path(c.OUT_DIR) / "fig_ebov_fig6d"
    fig.savefig(stem.with_suffix(".pdf"), format="pdf", bbox_inches="tight", pad_inches=0.06)
    fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.06)
    print(f"wrote {stem.with_suffix('.pdf')} (vector)")
    plt.close(fig)


if __name__ == "__main__":
    main()
