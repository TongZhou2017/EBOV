"""Package-relative paths for the figure scripts.

The package root is this directory tree. A checkout of that tree is enough
to resolve data and outputs.
"""
from __future__ import annotations

import os
from pathlib import Path

PACKAGE_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DATA_ROOT = PACKAGE_ROOT / "data"
DEFAULT_OUTPUT_ROOT = PACKAGE_ROOT / "outputs"
LIB_ROOT = PACKAGE_ROOT / "lib"


def _optional_repo_root() -> Path | None:
    env = os.environ.get("EBOV_PROJECT_ROOT", "").strip()
    if env:
        root = Path(env).expanduser().resolve()
        if root.is_dir():
            return root
    return None


REPO_ROOT = _optional_repo_root()


def analysis_script(*relative_parts: str, repo_relative: str | None = None) -> Path:
    """Resolve an analysis script shipped under ``lib/``, or from the repo."""
    packaged = LIB_ROOT.joinpath(*relative_parts)
    if packaged.is_file():
        return packaged
    if REPO_ROOT is not None and repo_relative:
        fallback = REPO_ROOT / repo_relative
        if fallback.is_file():
            return fallback
    return packaged


PATHS = {
    "s1_cell_data_dir": DEFAULT_DATA_ROOT / "FigS1",
    "fig2_cell_data_dir": DEFAULT_DATA_ROOT / "Fig2",
    "fig3_cell_data_dir": DEFAULT_DATA_ROOT / "Fig3",
    "fig4_cell_data_dir": DEFAULT_DATA_ROOT / "Fig4",
    "fig5_cell_data_dir": DEFAULT_DATA_ROOT / "Fig5",
    "fig6_cell_data_dir": DEFAULT_DATA_ROOT / "Fig6",
    "fig6s_cell_data_dir": DEFAULT_DATA_ROOT / "FigS6",
    "figS3_cell_data_dir": DEFAULT_DATA_ROOT / "FigS3",
    "figS4_cell_data_dir": DEFAULT_DATA_ROOT / "FigS4",
    "figS5_cell_data_dir": DEFAULT_DATA_ROOT / "FigS5",
    "fig2_script": analysis_script("fig2", "plot_fig2.R"),
    "fig3_script": analysis_script("fig3", "plot_fig3_selected.R"),
    "figS3_script": analysis_script("figs3", "plot_figs3.R"),
    "fig4_stats_script": analysis_script("fig4", "plot_fig4bc.R"),
    "fig5_main_script": analysis_script("fig5", "plot_fig5_main.R"),
    "figs4_script": analysis_script("figs4", "plot_figs4.R"),
    "figs5_script": analysis_script("figs5", "plot_figs5.R"),
}
