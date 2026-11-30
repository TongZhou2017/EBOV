"""Shared utilities for Figure S6 sub-panels."""
from __future__ import annotations

import io
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

# Paths can be overridden via environment variables set by the EBOV wrapper.
# Relative fallbacks assume the script is run from panels/; when invoked
# through EBOV the environment variables always take precedence.
_HERE = Path(__file__).resolve().parent
CELL_DATA: Path = Path(os.environ.get(
    "EBOV_FIG_DATA_DIR",
    _HERE.parent / "data" / "FigS6",
))
OUT_DIR: Path = Path(os.environ.get(
    "EBOV_FIG_OUTPUT_DIR",
    _HERE.parent / "outputs" / "FigS6",
))

DPI = 300
MM = 1 / 25.4


def mm(value: float) -> int:
    return int(round(value / 25.4 * DPI))


def load_fluorescence() -> pd.DataFrame:
    """Load replicate-level fluorescence values for Fig S6b.

    The source CSV must contain the columns ``compound``, ``replicate`` and
    ``fluorescence``.  No aggregation or renaming is performed here.
    """
    return pd.read_csv(CELL_DATA / "FigS6_fluorescence_wells.csv")


def plot_fluorescence(df: pd.DataFrame) -> Image.Image:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "font.size": 6,
            "axes.labelsize": 6,
            "xtick.labelsize": 5,
            "ytick.labelsize": 5,
            "axes.titlesize": 6.5,
            "axes.linewidth": 0.35,
            "xtick.major.width": 0.35,
            "ytick.major.width": 0.35,
            "xtick.major.size": 1.6,
            "ytick.major.size": 1.6,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    df = df.copy()
    seen = list(dict.fromkeys(df["compound"].astype(str)))
    controls = {"NC", "Blank", "Untreated"}
    order = [c for c in seen if c in controls] + [c for c in seen if c not in controls]
    df["compound"] = pd.Categorical(df["compound"], categories=order, ordered=True)
    summ = (
        df.groupby("compound", observed=True)
        .agg(mean_f=("fluorescence", "mean"), sem_f=("fluorescence", "std"), n=("fluorescence", "count"))
        .reset_index()
    )
    summ["sem_f"] = summ["sem_f"] / np.sqrt(summ["n"])
    summ["fill"] = summ["compound"].apply(lambda c: "NC" if str(c) in controls else "Compound")

    fig, ax = plt.subplots(figsize=(46 * MM, 80 * MM))
    fig.subplots_adjust(left=0.18, right=0.96, top=0.92, bottom=0.26)
    x = np.arange(len(summ))
    ax.bar(
        x,
        summ["mean_f"],
        color=["#2C2C2C" if f == "NC" else "#7A9BB8" for f in summ["fill"]],
        width=0.6,
    )
    ax.errorbar(x, summ["mean_f"], yerr=summ["sem_f"], fmt="none", ecolor="black", elinewidth=0.35, capsize=0.7)
    for i, comp in enumerate(order):
        vals = df[df["compound"] == comp]["fluorescence"].values
        jitter = np.random.default_rng(7).uniform(-0.08, 0.08, size=len(vals))
        ax.scatter(np.full(len(vals), i) + jitter, vals, color="black", s=3, zorder=3)

    ax.set_xticks(x)
    ax.set_xticklabels([str(v) for v in summ["compound"]], rotation=45, ha="right", va="top", fontsize=4.8)
    ax.set_ylabel("Fluorescence intensity", fontsize=6)
    ax.set_ylim(0, 8200)
    ax.set_yticks([0, 2000, 4000, 6000, 8000])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_title("Raw fluorescence", fontsize=6.5, fontweight="bold", pad=2)

    buf = io.BytesIO()
    fig.savefig(buf, dpi=DPI, bbox_inches="tight", pad_inches=0.01)
    buf.seek(0)
    plt.close(fig)
    return Image.open(buf).convert("RGB")


def save_panel(img: Image.Image, stem: str) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / stem
    img.save(out.with_suffix(".png"), dpi=(DPI, DPI))
    img.save(out.with_suffix(".pdf"), "PDF", resolution=DPI)
    print(f"wrote {out.with_suffix('.png')} {img.size}")
