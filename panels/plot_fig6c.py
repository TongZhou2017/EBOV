#!/usr/bin/env python3
"""Generate Figure 6c: ASO antiviral activity bar chart.

Percent infection is relative to not treated. Stars are one-sided
equal-variance Student t versus scramble.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams
from matplotlib.patches import Patch

import fig6_common as c

BLACK = "#1A1A1A"
LEGEND_ORDER = (
    "Untreated",
    "Scramble",
    "Non-conserved structure",
    "Positive control",
    "Conserved structure",
)
LEGEND_LABEL = {
    "Untreated": "Not treated",
    "Scramble": "Scramble",
    "Non-conserved structure": "Negative structure control",
    "Positive control": "Positive structure control",
    "Conserved structure": "Conserved structure",
}


def draw_bar(ax, summ, skip_star: set[str]) -> None:
    x = np.arange(len(summ))
    cols = [c.CLASS_COLORS.get(row["class"], "#2F6DB3") for _, row in summ.iterrows()]
    ax.bar(x, summ["percent"], color=cols, width=0.68, zorder=2, edgecolor="none")
    for index, row in summ.iterrows():
        y0 = float(row["percent"])
        y1 = y0 + float(row["percent_sd"])
        ax.plot(
            [index, index],
            [y0, y1],
            color="black",
            lw=0.7,
            zorder=3,
            solid_capstyle="butt",
        )
        ax.plot([index - 0.19, index + 0.19], [y1, y1], color="black", lw=0.7, zorder=3)
        if row["sample_id"] in skip_star:
            continue
        ax.text(
            index,
            min(y1 + 4.5, 142),
            c.star_label(float(row["pval"])),
            ha="center",
            va="bottom",
            fontsize=6.0,
            fontweight="normal",
            color=BLACK,
        )
    ax.set_ylim(0, 148)
    ax.set_yticks([0, 50, 100])
    ax.set_ylabel("Percent infection relative to not treated", fontsize=7.5, color=BLACK)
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
    ax.set_title("EBOV-GFP-ΔVP30", fontsize=7.5, fontweight="normal", color=BLACK, pad=6)


def legend_handles():
    return [
        Patch(facecolor=c.CLASS_COLORS[key], label=LEGEND_LABEL[key])
        for key in LEGEND_ORDER
    ]


def main() -> None:
    rcParams["font.family"] = "Arial"
    rcParams["pdf.fonttype"] = 42
    rcParams["ps.fonttype"] = 42

    wells = c.load_wells()
    aso_wells = wells[wells["panel"] == "ASO"].copy()
    aso_summ = c.summarise(aso_wells)
    ref_sample = c.ref_sample_id(aso_wells, "is_ref")
    star_ref = (
        c.ref_sample_id(aso_wells, "is_star_ref")
        if "is_star_ref" in aso_wells.columns
        else ref_sample
    )
    aso_pct = c.as_percent_of(aso_summ, ref_sample)
    aso_pct["pval"] = aso_pct["sample_id"].apply(
        lambda s: c.student_t_test(aso_wells, s, star_ref)
    )

    fig, ax = plt.subplots(figsize=(95 / 25.4, 58 / 25.4), dpi=300)
    draw_bar(ax, aso_pct, {ref_sample, star_ref})
    fig.legend(
        handles=legend_handles(),
        frameon=False,
        fontsize=6.0,
        loc="upper center",
        ncol=3,
        bbox_to_anchor=(0.5, 1.02),
        handlelength=1.0,
        columnspacing=1.2,
        handletextpad=0.4,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.90))

    c.OUT_DIR.mkdir(parents=True, exist_ok=True)
    stem = Path(c.OUT_DIR) / "fig_ebov_fig6c"
    fig.savefig(stem.with_suffix(".pdf"), format="pdf", bbox_inches="tight", pad_inches=0.04)
    fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.04)
    aso_pct.to_csv(Path(c.OUT_DIR) / "fig6c_percent_stars.csv", index=False)
    print(f"wrote {stem.with_suffix('.png')}")
    plt.close(fig)


if __name__ == "__main__":
    main()
