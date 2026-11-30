"""Shared utilities for Figure 6 sub-panels.

This module is imported by plot_fig6b.py / plot_fig6c.py / plot_fig6d.py /
plot_fig6e.py so that each panel can be reproduced independently.  No whole
figure is assembled here.
"""
from __future__ import annotations

import io
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont
from scipy import stats
from scipy.optimize import curve_fit

# Paths can be overridden via environment variables set by the EBOV wrapper.
# Relative fallbacks assume the script is run from panels/; when invoked
# through EBOV the environment variables always take precedence.
_HERE = Path(__file__).resolve().parent
CELL_DATA: Path = Path(os.environ.get(
    "EBOV_FIG_DATA_DIR",
    _HERE.parent / "data" / "Fig6",
))
OUT_DIR: Path = Path(os.environ.get(
    "EBOV_FIG_OUTPUT_DIR",
    _HERE.parent / "outputs" / "Fig6",
))

FONT = "/usr/share/fonts/truetype/msttcorefonts/Arial.ttf"
FONT_BOLD = "/usr/share/fonts/truetype/msttcorefonts/Arial_Bold.ttf"

DPI = 200
MM = 1 / 25.4


def mm(value: float) -> int:
    return int(round(value / 25.4 * DPI))


CLASS_COLORS = {
    "Untreated": "#2C2C2C",
    "Scramble": "#4A4A4A",
    "Positive control": "#22AC38",
    "Conserved structure": "#2F6DB3",
    "Non-conserved structure": "#D3D3D3",
    "Remdesivir": "#2E7D32",
    "MST candidate": "#7A9BB8",
}


def apply_qc_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "font.size": 6,
            "axes.labelsize": 6,
            "xtick.labelsize": 5.5,
            "ytick.labelsize": 5.5,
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


def _first_data_file(*patterns: str) -> Path:
    for pattern in patterns:
        hits = sorted(CELL_DATA.glob(pattern))
        if hits:
            return hits[0]
    raise FileNotFoundError(
        f"no input matching {patterns!r} under {CELL_DATA}"
    )


def load_wells() -> pd.DataFrame:
    """Load ASO/MST well counts.

    The source CSV contains the samples for Fig 6c/6d, in the desired display
    order, together with ``x_label``, ``class``, ``is_ref`` and optional
    ``is_star_ref`` columns.  Percent infection uses ``is_ref``; ASO stars use
    ``is_star_ref`` when that column is present.
    """
    return pd.read_csv(_first_data_file(
        "Fig6_aso_mst_gfp_wells.csv",
        "*wells.csv",
    ))


def summarise(df: pd.DataFrame) -> pd.DataFrame:
    return (
        df.groupby(["panel", "sample_id", "x_label", "class"], sort=False)
        .agg(
            mean_gfp=("gfp_positive_cells", "mean"),
            sd_gfp=("gfp_positive_cells", "std"),
            n=("gfp_positive_cells", "count"),
        )
        .reset_index()
    )


def as_percent_of(summ: pd.DataFrame, ref_sample: str) -> pd.DataFrame:
    ref_mean = summ.loc[summ["sample_id"] == ref_sample, "mean_gfp"].iloc[0]
    summ = summ.copy()
    summ["percent"] = 100 * summ["mean_gfp"] / ref_mean
    summ["percent_sd"] = 100 * summ["sd_gfp"] / ref_mean
    return summ


def star_label(p: float) -> str:
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "n.s."


def student_t_test(wells: pd.DataFrame, test_sample: str, ref_sample: str) -> float:
    test_vals = wells[wells["sample_id"] == test_sample]["gfp_positive_cells"].values
    ref_vals = wells[wells["sample_id"] == ref_sample]["gfp_positive_cells"].values
    return stats.ttest_ind(
        test_vals, ref_vals, equal_var=True, alternative="less"
    ).pvalue


def ref_sample_id(wells: pd.DataFrame, column: str = "is_ref") -> str:
    if column not in wells.columns:
        raise ValueError(f"missing {column} in well table")
    flagged = wells.loc[wells[column].fillna(False), "sample_id"]
    if flagged.empty:
        raise ValueError(f"no {column}=True row in well table")
    return str(flagged.iloc[0])


def plot_bar_chart(
    summ: pd.DataFrame,
    ref_sample: str,
    y_title: str,
    y_max: float = 140,
    title: str | None = None,
    *,
    show_ref_line: bool = True,
) -> plt.Figure:
    apply_qc_style()
    fig, ax = plt.subplots(figsize=(46 * MM, 40 * MM))
    fig.subplots_adjust(left=0.18, right=0.97, top=0.90, bottom=0.30)

    summ = summ.copy()
    summ["color"] = summ["class"].map(CLASS_COLORS)
    x = np.arange(len(summ))
    ax.bar(x, summ["percent"], color=summ["color"], width=0.64, edgecolor="none")
    ax.errorbar(
        x,
        summ["percent"],
        yerr=summ["percent_sd"],
        fmt="none",
        ecolor="black",
        elinewidth=0.35,
        capsize=0.7,
    )

    skip_star = {ref_sample}
    star_ref = summ.attrs.get("star_ref_sample")
    if star_ref:
        skip_star.add(star_ref)
    for i, row in summ.iterrows():
        if row["sample_id"] in skip_star:
            continue
        star = star_label(row["pval"])
        y = row["percent"] + row["percent_sd"] + 3
        ax.text(x[i], y, star, ha="center", va="bottom", fontsize=5.5, fontweight="normal", color="black")

    ax.axhline(0, color="#888888", linewidth=0.28)
    if show_ref_line:
        ax.axhline(100, color="#888888", linewidth=0.25, linestyle="--")
    ax.set_xticks(x)
    ax.set_xticklabels(summ["x_label"], rotation=45, ha="right", va="top", fontsize=5.5)
    ax.set_ylim(0, y_max)
    ax.set_yticks([0, 50, 100])
    ax.set_ylabel(y_title, fontsize=6, labelpad=1)
    ax.set_xlabel(None)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if title:
        ax.set_title(title, fontsize=6.5, fontweight="normal", pad=2)
    return fig


def logistic4(logx, bottom, top, log_ic, hill):
    return bottom + (top - bottom) / (1 + 10 ** ((log_ic - logx) * hill))


def fit4pl(conc, y, ascending: bool = True):
    logx = np.log10(conc)
    ok = np.isfinite(y)
    p0 = [np.nanmin(y), np.nanmax(y), np.median(logx[ok]), 1.0 if ascending else -1.0]
    return curve_fit(logistic4, logx[ok], y[ok], p0=p0, maxfev=200000)[0]


def _concentration_at_response(
    bottom: float, top: float, log_ic: float, hill: float, target: float = 50.0
) -> float | None:
    """Return the concentration (µM) at which a 4PL curve crosses ``target``."""
    if not np.isfinite(bottom) or not np.isfinite(top) or hill == 0:
        return None
    if (bottom - target) * (top - target) > 0:
        return None
    logx = log_ic - np.log10((top - target) / (target - bottom)) / hill
    return float(10 ** logx)


def plot_dose_response() -> plt.Figure:
    apply_qc_style()
    df = pd.read_csv(_first_data_file(
        "Fig6e_dose_response.csv",
        "*dose_response.csv",
    ))
    conc = df["concentration_uM"].values
    inh = df[["inhibition_rep1", "inhibition_rep2"]].values
    via = df[["viability_rep1", "viability_rep2"]].values

    inh_mean = np.nanmean(inh, axis=1)
    # n = 2: error bars are the sample SD, not SEM.
    inh_sd = np.nanstd(inh, axis=1, ddof=1)
    via_mean = np.nanmean(via, axis=1)
    via_sd = np.nanstd(via, axis=1, ddof=1)

    logx = np.log10(conc)
    grid = np.linspace(logx.min() - 0.15, logx.max() + 0.15, 400)
    p_inh = fit4pl(conc, inh_mean, True)
    p_via = fit4pl(conc, via_mean, False)

    fig, ax = plt.subplots(figsize=(46 * MM, 40 * MM))
    fig.subplots_adjust(left=0.20, right=0.97, top=0.86, bottom=0.20)

    ax.plot(grid, logistic4(grid, *p_inh), "-", color="black", lw=0.7, zorder=2)
    ax.plot(grid, logistic4(grid, *p_via), "-", color="#D7191C", lw=0.7, zorder=2)
    ax.errorbar(
        logx,
        inh_mean,
        yerr=inh_sd,
        fmt="o",
        ms=2.0,
        mfc="black",
        mec="black",
        ecolor="black",
        elinewidth=0.35,
        capsize=0.7,
        ls="none",
        zorder=3,
        label="Inhibition of viral replication",
    )
    ax.errorbar(
        logx,
        via_mean,
        yerr=via_sd,
        fmt="s",
        ms=2.0,
        mfc="#D7191C",
        mec="#D7191C",
        ecolor="#D7191C",
        elinewidth=0.35,
        capsize=0.7,
        ls="none",
        zorder=3,
        label="Cell viability",
    )

    ic50 = _concentration_at_response(*p_inh, 50.0)
    cc50 = _concentration_at_response(*p_via, 50.0)
    ic50_text = f"{ic50:.2f} µM" if ic50 is not None else "N.D."
    cc50_text = f"{cc50:.2f} µM" if cc50 is not None else "> 100 µM"
    ax.text(
        0.03,
        0.98,
        f"IC$^{50}$ = {ic50_text}\nCC$^{50}$ = {cc50_text}",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=5,
        linespacing=1.25,
    )
    compound = ""
    if "compound" in df.columns and len(df):
        compound = str(df["compound"].iloc[0]).strip()
    ax.set_title(compound or "Dose response", pad=1.2, fontweight="bold", fontsize=6.5)
    ax.axhline(0, color="0.75", lw=0.3, zorder=1)
    ax.set_xlabel("log$_{10}$[concentration] (µM)", labelpad=1)
    ax.set_ylabel("Percent (%)", labelpad=1)
    ax.set_xticks([-3, -2, -1, 0, 1, 2])
    ax.set_yticks([-25, 0, 25, 50, 75, 100])
    ax.set_ylim(-45, 140)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    return fig


def render_structures(width_px: int, height_px: int) -> Image.Image:
    ss_dir = CELL_DATA / "ss_fig6b"
    labels: list[tuple[str, str]] = []
    win_path = ss_dir / "fig6b_windows.tsv"
    if win_path.is_file():
        windows = pd.read_csv(win_path)
        id_col = "id" if "id" in windows.columns else windows.columns[0]
        for stem in windows[id_col].astype(str):
            labels.append((stem, stem))
    if not labels:
        for png in sorted(ss_dir.glob("cropped_*.png")):
            stem = png.stem
            if stem.startswith("cropped_"):
                stem = stem[len("cropped_"):]
            labels.append((stem, stem))
    if not labels:
        raise FileNotFoundError(f"no structure cartoons under {ss_dir}")
    canvas = Image.new("RGB", (width_px, height_px), "white")
    draw = ImageDraw.Draw(canvas)
    font = ImageFont.truetype(FONT_BOLD, mm(2.2))

    cols = 5
    gap_x = mm(1.4)
    gap_y = mm(1.0)
    label_h = mm(4.0)
    rows = 2
    cell_h = (height_px - gap_y * (rows - 1) - label_h * rows) // rows
    cell_w = (width_px - gap_x * (cols - 1)) // cols

    for idx, (stem, label) in enumerate(labels):
        c = idx % cols
        r = idx // cols
        x = c * (cell_w + gap_x)
        y = r * (cell_h + gap_y + label_h)
        img = Image.open(CELL_DATA / "ss_fig6b" / f"cropped_{stem}.png").convert("RGB")
        scale = min(cell_w / img.width, cell_h / img.height)
        new_size = (max(1, int(img.width * scale)), max(1, int(img.height * scale)))
        img = img.resize(new_size, Image.Resampling.LANCZOS)
        ox = x + (cell_w - img.width) // 2
        oy = y + label_h + (cell_h - img.height) // 2
        canvas.paste(img, (ox, oy))
        bbox = draw.textbbox((0, 0), label, font=font)
        tw = bbox[2] - bbox[0]
        draw.text((x + (cell_w - tw) // 2, y), label, fill="black", font=font)
    return canvas


def fig_to_image(fig: plt.Figure) -> Image.Image:
    buf = io.BytesIO()
    fig.savefig(buf, dpi=DPI, bbox_inches="tight", pad_inches=0.01)
    buf.seek(0)
    img = Image.open(buf).convert("RGB")
    plt.close(fig)
    return img


def save_panel(img: Image.Image, stem: str) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / stem
    img.save(out.with_suffix(".png"), dpi=(DPI, DPI))
    img.save(out.with_suffix(".pdf"), "PDF", resolution=DPI)
    print(f"wrote {out.with_suffix('.png')} {img.size}")
