"""Mapping from sub-figure labels to analysis scripts.

Each recipe is a dictionary with the following keys:

- ``name``: canonical sub-figure label (e.g. ``FigS1a``).
- ``description``: one-line description for help text.
- ``script`` or ``steps``: source script path(s) to execute.
- ``output``: primary output file/directory produced.
- ``cwd``: working directory for default execution (defaults to script parent).
- ``default_data_dir``: absolute path that the script treats as its data root.
- ``default_output_dir``: absolute path that the script writes into.
- ``path_replacements``: extra literal replacements for custom-data mode.
- ``siblings``: sibling scripts that must be copied next to the shim.
- ``supports_custom_data``: whether ``--data-dir`` / ``--output-dir`` work.

Recipes are thin wrappers around the panel scripts in ``panels/`` and
``lib/``.
"""
from __future__ import annotations

from pathlib import Path

from .config import DEFAULT_OUTPUT_ROOT, PATHS


# Directory constants are derived from this file's location so no
# server-specific absolute paths are hard-coded.
PACKAGE_DIR = Path(__file__).resolve().parent
PANELS = PACKAGE_DIR.parent / "panels"


_S1_DATA = str(PATHS["s1_cell_data_dir"])
_S1_SIBLINGS = [
    str(PANELS / "figs1_common.R"),
    str(PANELS / "figs1_roc.py"),
    str(PANELS / "panel_common.R"),
]


RECIPES: dict[str, dict] = {
    "FigS1a": {
        "name": "FigS1a",
        "description": "ROC curve for Huh7 18S rRNA computed from SHAPE .out, accessibility, and human_small.dot.",
        "supports_custom_data": True,
        "computed_output": True,
        "script": str(PANELS / "plot_figS1a.R"),
        "cwd": str(PANELS),
        "default_data_dir": _S1_DATA,
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS1a"),
        "siblings": _S1_SIBLINGS,
        "path_replacements": {
            _S1_DATA: "{DATA_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "FigS1a"): "{OUTPUT_DIR}",
        },
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS1a/fig_ebov_figS1a.png"),
        "output_under_data_dir": "fig_ebov_figS1a.png",
    },
    "FigS1b": {
        "name": "FigS1b",
        "description": "ROC curve for Huh7 28S rRNA computed from SHAPE .out, accessibility, and human_large.dot.",
        "supports_custom_data": True,
        "computed_output": True,
        "script": str(PANELS / "plot_figS1b.R"),
        "cwd": str(PANELS),
        "default_data_dir": _S1_DATA,
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS1b"),
        "siblings": _S1_SIBLINGS,
        "path_replacements": {
            _S1_DATA: "{DATA_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "FigS1b"): "{OUTPUT_DIR}",
        },
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS1b/fig_ebov_figS1b.png"),
        "output_under_data_dir": "fig_ebov_figS1b.png",
    },
    "FigS1c": {
        "name": "FigS1c",
        "description": "ROC curve for Vero 18S rRNA computed from SHAPE .out, accessibility, and human_small.dot.",
        "supports_custom_data": True,
        "computed_output": True,
        "script": str(PANELS / "plot_figS1c.R"),
        "cwd": str(PANELS),
        "default_data_dir": _S1_DATA,
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS1c"),
        "siblings": _S1_SIBLINGS,
        "path_replacements": {
            _S1_DATA: "{DATA_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "FigS1c"): "{OUTPUT_DIR}",
        },
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS1c/fig_ebov_figS1c.png"),
        "output_under_data_dir": "fig_ebov_figS1c.png",
    },
    "FigS1d": {
        "name": "FigS1d",
        "description": "ROC curve for Vero 28S rRNA computed from SHAPE .out, accessibility, and human_large.dot.",
        "supports_custom_data": True,
        "computed_output": True,
        "script": str(PANELS / "plot_figS1d.R"),
        "cwd": str(PANELS),
        "default_data_dir": _S1_DATA,
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS1d"),
        "siblings": _S1_SIBLINGS,
        "path_replacements": {
            _S1_DATA: "{DATA_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "FigS1d"): "{OUTPUT_DIR}",
        },
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS1d/fig_ebov_figS1d.png"),
        "output_under_data_dir": "fig_ebov_figS1d.png",
    },

    # ------------------------------------------------------------------
    # Figure 2 – positive- and negative-sense SHAPE landscapes
    # ------------------------------------------------------------------
    "Fig2a": {
        "name": "Fig2a",
        "description": "Genome-wide SHAPE reactivity tracks.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig2a.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig2_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig2a"),
        "siblings": [
            str(PANELS / "fig2_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig2a/fig_ebov_fig2a.png"),
        "output_under_data_dir": "fig_ebov_fig2a.png",
    },
    "Fig2b": {
        "name": "Fig2b",
        "description": "Sequencing depth profiles.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig2b.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig2_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig2b"),
        "siblings": [
            str(PANELS / "fig2_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig2b/fig_ebov_fig2b.png"),
        "output_under_data_dir": "fig_ebov_fig2b.png",
    },
    "Fig2c": {
        "name": "Fig2c",
        "description": "In vivo–in vitro |ΔSHAPE| violin plot.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig2c.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig2_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig2c"),
        "siblings": [
            str(PANELS / "fig2_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig2c/fig_ebov_fig2c.png"),
        "output_under_data_dir": "fig_ebov_fig2c.png",
    },
    "Fig2d": {
        "name": "Fig2d",
        "description": "TSS metagene profiles.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig2d.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig2_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig2d"),
        "siblings": [
            str(PANELS / "fig2_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig2d/fig_ebov_fig2d.png"),
        "output_under_data_dir": "fig_ebov_fig2d.png",
    },
    "Fig2e": {
        "name": "Fig2e",
        "description": "TSS structural similarity.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig2e.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig2_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig2e"),
        "siblings": [
            str(PANELS / "fig2_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig2e/fig_ebov_fig2e.png"),
        "output_under_data_dir": "fig_ebov_fig2e.png",
    },
    "Fig2f": {
        "name": "Fig2f",
        "description": "SHAPE-constrained vs sequence-only TSS similarity.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig2f.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig2_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig2f"),
        "siblings": [
            str(PANELS / "fig2_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig2f/fig_ebov_fig2f.png"),
        "output_under_data_dir": "fig_ebov_fig2f.png",
    },

    # ------------------------------------------------------------------
    # Figure S2 – genome-wide profiles and in vivo–in vitro differences
    # ------------------------------------------------------------------
    "FigS2a": {
        "name": "FigS2a",
        "description": "Genome-wide SHAPE reactivity tracks.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_figS2a.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig2_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS2a"),
        "siblings": [
            str(PANELS / "fig2_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS2a/fig_ebov_figS2a.png"),
        "output_under_data_dir": "fig_ebov_figS2a.png",
    },
    "FigS2b": {
        "name": "FigS2b",
        "description": "mRNA/cRNA fraction estimate.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_figS2b.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig2_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS2b"),
        "siblings": [
            str(PANELS / "fig2_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS2b/fig_ebov_figS2b.png"),
        "output_under_data_dir": "fig_ebov_figS2b.png",
    },
    "FigS2c": {
        "name": "FigS2c",
        "description": "Genome-wide ΔSHAPE tracks.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_figS2c.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig2_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS2c"),
        "siblings": [
            str(PANELS / "fig2_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS2c/fig_ebov_figS2c.png"),
        "output_under_data_dir": "fig_ebov_figS2c.png",
    },

    # ------------------------------------------------------------------
    # Figure 3 – same-locus structures (composite)
    # ------------------------------------------------------------------
    "Fig3a": {
        "name": "Fig3a",
        "description": "Genome-wide structure similarity heatmap.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig3a.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig3_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig3a"),
        "siblings": [
            str(PANELS / "fig3_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig3a/fig_ebov_fig3a.png"),
        "output_under_data_dir": "fig_ebov_fig3a.png",
    },
    "Fig3b": {
        "name": "Fig3b",
        "description": "Structure similarity boxplot.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig3b.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig3_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig3b"),
        "siblings": [
            str(PANELS / "fig3_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig3b/fig_ebov_fig3b.png"),
        "output_under_data_dir": "fig_ebov_fig3b.png",
    },
    "Fig3c": {
        "name": "Fig3c",
        "description": "Same-locus elements by region.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig3c.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig3_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig3c"),
        "siblings": [
            str(PANELS / "fig3_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig3c/fig_ebov_fig3c.png"),
        "output_under_data_dir": "fig_ebov_fig3c.png",
    },
    "Fig3d": {
        "name": "Fig3d",
        "description": "Same-locus structure cartoon.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig3d.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig3_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig3d"),
        "siblings": [
            str(PANELS / "fig3_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig3d/fig_ebov_fig3d.png"),
        "output_under_data_dir": "fig_ebov_fig3d.png",
    },
    "Fig3e": {
        "name": "Fig3e",
        "description": "Same-locus structure cartoon.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig3e.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig3_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig3e"),
        "siblings": [
            str(PANELS / "fig3_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig3e/fig_ebov_fig3e.png"),
        "output_under_data_dir": "fig_ebov_fig3e.png",
    },
    "Fig3f": {
        "name": "Fig3f",
        "description": "Same-locus structure cartoon.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig3f.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig3_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig3f"),
        "siblings": [
            str(PANELS / "fig3_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig3f/fig_ebov_fig3f.png"),
        "output_under_data_dir": "fig_ebov_fig3f.png",
    },
    "Fig3g": {
        "name": "Fig3g",
        "description": "Same-locus structure cartoon.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig3g.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig3_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig3g"),
        "siblings": [
            str(PANELS / "fig3_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig3g/fig_ebov_fig3g.png"),
        "output_under_data_dir": "fig_ebov_fig3g.png",
    },
    "Fig3h": {
        "name": "Fig3h",
        "description": "Same-locus structure cartoon.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig3h.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig3_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig3h"),
        "siblings": [
            str(PANELS / "fig3_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig3h/fig_ebov_fig3h.png"),
        "output_under_data_dir": "fig_ebov_fig3h.png",
    },
    "Fig3i": {
        "name": "Fig3i",
        "description": "Same-locus structure cartoon.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig3i.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig3_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig3i"),
        "siblings": [
            str(PANELS / "fig3_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig3i/fig_ebov_fig3i.png"),
        "output_under_data_dir": "fig_ebov_fig3i.png",
    },
    "Fig3j": {
        "name": "Fig3j",
        "description": "Same-locus structure cartoon.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig3j.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig3_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig3j"),
        "siblings": [
            str(PANELS / "fig3_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig3j/fig_ebov_fig3j.png"),
        "output_under_data_dir": "fig_ebov_fig3j.png",
    },
    "Fig3k": {
        "name": "Fig3k",
        "description": "Same-locus structure cartoon.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig3k.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig3_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig3k"),
        "siblings": [
            str(PANELS / "fig3_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig3k/fig_ebov_fig3k.png"),
        "output_under_data_dir": "fig_ebov_fig3k.png",
    },
    "Fig3l": {
        "name": "Fig3l",
        "description": "Same-locus structure cartoon.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig3l.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig3_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig3l"),
        "siblings": [
            str(PANELS / "fig3_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig3l/fig_ebov_fig3l.png"),
        "output_under_data_dir": "fig_ebov_fig3l.png",
    },

    # ------------------------------------------------------------------
    # Figure 4 – mRNA architecture (per-panel outputs)
    # ------------------------------------------------------------------
    "Fig4a": {
        "name": "Fig4a",
        "description": "Genome-wide RNA secondary structure map.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig4a.py"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig4_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig4a"),
        "siblings": [
            str(PANELS / "fig4_common.py"),
        ],
        "path_replacements": {
            str(PATHS["fig4_cell_data_dir"]): "{DATA_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "Fig4a"): "{OUTPUT_DIR}",
        },
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig4a/fig_ebov_fig4a.png"),
        "output_under_data_dir": "fig_ebov_fig4a.png",
    },
    "Fig4b": {
        "name": "Fig4b",
        "description": "Paired fraction in vitro vs in vivo.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig4b.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig4_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig4b"),
        "siblings": [
            str(PANELS / "fig4_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig4b/fig_ebov_fig4b.png"),
        "output_under_data_dir": "fig_ebov_fig4b.png",
    },
    "Fig4c": {
        "name": "Fig4c",
        "description": "Paired fraction by genomic region.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig4c.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig4_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig4c"),
        "siblings": [
            str(PANELS / "fig4_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig4c/fig_ebov_fig4c.png"),
        "output_under_data_dir": "fig_ebov_fig4c.png",
    },

    # ------------------------------------------------------------------
    # Figure 5 – evolutionary constraint
    # ------------------------------------------------------------------
    "Fig5a": {
        "name": "Fig5a",
        "description": "dS in unpaired vs paired regions.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig5a.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig5_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig5a"),
        "siblings": [
            str(PANELS / "fig5_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig5a/fig_ebov_fig5a.png"),
    },
    "Fig5b": {
        "name": "Fig5b",
        "description": "dN in unpaired vs paired regions.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig5b.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig5_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig5b"),
        "siblings": [
            str(PANELS / "fig5_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig5b/fig_ebov_fig5b.png"),
    },
    "Fig5c": {
        "name": "Fig5c",
        "description": "SHAPE reactivity by structural category.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig5c.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig5_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig5c"),
        "siblings": [
            str(PANELS / "fig5_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig5c/fig_ebov_fig5c.png"),
    },
    "Fig5d": {
        "name": "Fig5d",
        "description": "Gini coefficient by structural category.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig5d.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig5_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig5d"),
        "siblings": [
            str(PANELS / "fig5_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig5d/fig_ebov_fig5d.png"),
    },
    "Fig5e": {
        "name": "Fig5e",
        "description": "RNA structure cartoon.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_fig5e.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig5_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig5e"),
        "siblings": [
            str(PANELS / "fig5_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig5e/fig_ebov_fig5e.png"),
    },

    # ------------------------------------------------------------------
    # Figure S3 – same-locus structure statistics
    # ------------------------------------------------------------------
    "FigS3a": {
        "name": "FigS3a",
        "description": "Genome-wide structure similarity heatmap.",
        "supports_custom_data": True,
        "steps": [
            {
                "script": str(PANELS / "plot_figS3a.R"),
                "cwd": str(PANELS),
                "default_data_dir": str(PATHS["figS3_cell_data_dir"]),
                "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS3a"),
                "workspace_mode": False,
                "siblings": [
                    str(PANELS / "figs3_common.R"),
                    str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
                ],
            },
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS3a" / "fig_ebov_figS3a.png"),
        "output_under_data_dir": "fig_ebov_figS3a.png",
    },
    "FigS3b": {
        "name": "FigS3b",
        "description": "Overlap of same-locus structural element clusters.",
        "supports_custom_data": True,
        "steps": [
            {
                "script": str(PANELS / "plot_figS3b.R"),
                "cwd": str(PANELS),
                "default_data_dir": str(PATHS["figS3_cell_data_dir"]),
                "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS3b"),
                "workspace_mode": False,
                "siblings": [
                    str(PANELS / "figs3_common.R"),
                    str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
                ],
            },
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS3b" / "fig_ebov_figS3b.png"),
        "output_under_data_dir": "fig_ebov_figS3b.png",
    },
    "FigS3c": {
        "name": "FigS3c",
        "description": "SHAPE-constrained vs sequence-only structure similarity.",
        "supports_custom_data": True,
        "steps": [
            {
                "script": str(PANELS / "plot_figS3c.R"),
                "cwd": str(PANELS),
                "default_data_dir": str(PATHS["figS3_cell_data_dir"]),
                "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS3c"),
                "workspace_mode": False,
                "siblings": [
                    str(PANELS / "figs3_common.R"),
                    str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
                ],
            },
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS3c" / "fig_ebov_figS3c.png"),
        "output_under_data_dir": "fig_ebov_figS3c.png",
    },
    "FigS3d": {
        "name": "FigS3d",
        "description": "Number of same-locus structural elements by region.",
        "supports_custom_data": True,
        "steps": [
            {
                "script": str(PANELS / "plot_figS3d.R"),
                "cwd": str(PANELS),
                "default_data_dir": str(PATHS["figS3_cell_data_dir"]),
                "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS3d"),
                "workspace_mode": False,
                "siblings": [
                    str(PANELS / "figs3_common.R"),
                    str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
                ],
            },
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS3d" / "fig_ebov_figS3d.png"),
        "output_under_data_dir": "fig_ebov_figS3d.png",
    },
    "FigS3e": {
        "name": "FigS3e",
        "description": "Same-locus elements per kb by region.",
        "supports_custom_data": True,
        "steps": [
            {
                "script": str(PANELS / "plot_figS3e.R"),
                "cwd": str(PANELS),
                "default_data_dir": str(PATHS["figS3_cell_data_dir"]),
                "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS3e"),
                "workspace_mode": False,
                "siblings": [
                    str(PANELS / "figs3_common.R"),
                    str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
                ],
            },
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS3e" / "fig_ebov_figS3e.png"),
        "output_under_data_dir": "fig_ebov_figS3e.png",
    },

    # ------------------------------------------------------------------
    # Figure S4 – phylogenetic framework
    # ------------------------------------------------------------------
    "FigS4a": {
        "name": "FigS4a",
        "description": "Phylogenetic tree and metadata heatmap.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_figS4a.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["figS4_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS4a"),
        "siblings": [
            str(PANELS / "figs4_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS4a" / "fig_ebov_figS4a.png"),
    },
    "FigS4b": {
        "name": "FigS4b",
        "description": "Substitution rate correlation.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_figS4b.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["figS4_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS4b"),
        "siblings": [
            str(PANELS / "figs4_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS4b" / "fig_ebov_figS4b.png"),
    },
    "FigS4c": {
        "name": "FigS4c",
        "description": "Outbreak-year sampling of genomes.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_figS4c.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["figS4_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS4c"),
        "siblings": [
            str(PANELS / "figs4_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS4c" / "fig_ebov_figS4c.png"),
    },
    "FigS4d": {
        "name": "FigS4d",
        "description": "Pairwise substitutions.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_figS4d.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["figS4_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS4d"),
        "siblings": [
            str(PANELS / "figs4_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS4d" / "fig_ebov_figS4d.png"),
    },

    # ------------------------------------------------------------------
    # Figure S5 – BDBV covariation structures (per-panel outputs)
    # ------------------------------------------------------------------
    "FigS5a": {
        "name": "FigS5a",
        "description": "BDBV phylogenetic tree.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_figS5a.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["figS5_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS5a"),
        "siblings": [
            str(PANELS / "figs5_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS5a" / "fig_ebov_figS5a.png"),
    },
    "FigS5b": {
        "name": "FigS5b",
        "description": "Sequence identity vs Mayinga.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_figS5b.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["figS5_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS5b"),
        "siblings": [
            str(PANELS / "figs5_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS5b" / "fig_ebov_figS5b.png"),
    },
    "FigS5c": {
        "name": "FigS5c",
        "description": "Covariation sites table.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_figS5c.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["figS5_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS5c"),
        "siblings": [
            str(PANELS / "figs5_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS5c" / "fig_ebov_figS5c.png"),
    },
    "FigS5d": {
        "name": "FigS5d",
        "description": "Pair-retention score boxplot; MW P vs matched and lowSS.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_figS5d.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["figS5_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS5d"),
        "siblings": [
            str(PANELS / "figs5_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS5d" / "fig_ebov_figS5d.png"),
    },
    "FigS5e": {
        "name": "FigS5e",
        "description": "Pair-retention score vs sequence identity.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_figS5e.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["figS5_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS5e"),
        "siblings": [
            str(PANELS / "figs5_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS5e" / "fig_ebov_figS5e.png"),
    },
    "FigS5f": {
        "name": "FigS5f",
        "description": "Structure-element details.",
        "supports_custom_data": True,
        "script": str(PANELS / "plot_figS5f.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["figS5_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS5f"),
        "siblings": [
            str(PANELS / "figs5_common.R"),
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS5f" / "fig_ebov_figS5f.png"),
    },


    # ------------------------------------------------------------------
    # Figure 6 – antisense and small-molecule targeting
    # ------------------------------------------------------------------
    "Fig6b": {
        "name": "Fig6b",
        "description": "SHAPE-constrained secondary structure cartoons.",
        "supports_custom_data": True,
        "computed_output": True,
        "script": str(PANELS / "plot_fig6b.py"),
        "cwd": str(PANELS),
        "siblings": [
            str(PANELS / "fig6_common.py"),
        ],
        "default_data_dir": str(PATHS["fig6_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig6b"),
        "path_replacements": {
            str(PATHS["fig6_cell_data_dir"]): "{DATA_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "Fig6b"): "{OUTPUT_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "Fig6"): "{OUTPUT_DIR}",
        },
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig6b/fig_ebov_fig6b.png"),
        "output_under_data_dir": "fig_ebov_fig6b.png",
    },
    "Fig6c": {
        "name": "Fig6c",
        "description": "ASO antiviral activity relative to not treated; stars versus scramble.",
        "supports_custom_data": True,
        "computed_output": True,
        "script": str(PANELS / "plot_fig6c.py"),
        "cwd": str(PANELS),
        "siblings": [
            str(PANELS / "fig6_common.py"),
        ],
        "default_data_dir": str(PATHS["fig6_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig6c"),
        "path_replacements": {
            str(PATHS["fig6_cell_data_dir"]): "{DATA_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "Fig6c"): "{OUTPUT_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "Fig6"): "{OUTPUT_DIR}",
        },
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig6c/fig_ebov_fig6c.png"),
        "output_under_data_dir": "fig_ebov_fig6c.png",
    },
    "Fig6d": {
        "name": "Fig6d",
        "description": "Small-molecule antiviral activity bar plot.",
        "supports_custom_data": True,
        "computed_output": True,
        "script": str(PANELS / "plot_fig6d.py"),
        "cwd": str(PANELS),
        "siblings": [
            str(PANELS / "fig6_common.py"),
        ],
        "default_data_dir": str(PATHS["fig6_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig6d"),
        "path_replacements": {
            str(PATHS["fig6_cell_data_dir"]): "{DATA_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "Fig6d"): "{OUTPUT_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "Fig6"): "{OUTPUT_DIR}",
        },
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig6d/fig_ebov_fig6d.png"),
        "output_under_data_dir": "fig_ebov_fig6d.png",
    },
    "Fig6e": {
        "name": "Fig6e",
        "description": "Dose-response curve.",
        "supports_custom_data": True,
        "computed_output": True,
        "script": str(PANELS / "plot_fig6e.py"),
        "cwd": str(PANELS),
        "siblings": [
            str(PANELS / "fig6_common.py"),
        ],
        "default_data_dir": str(PATHS["fig6_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "Fig6e"),
        "path_replacements": {
            str(PATHS["fig6_cell_data_dir"]): "{DATA_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "Fig6e"): "{OUTPUT_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "Fig6"): "{OUTPUT_DIR}",
        },
        "output": str(DEFAULT_OUTPUT_ROOT / "Fig6e/fig_ebov_fig6e.png"),
        "output_under_data_dir": "fig_ebov_fig6e.png",
    },

    # ------------------------------------------------------------------
    # Figure S6 – MST and raw fluorescence (per-panel outputs)
    # ------------------------------------------------------------------
    "FigS6a": {
        "name": "FigS6a",
        "description": "MST dose-response binding curves with in-panel 2D structures.",
        "supports_custom_data": True,
        "computed_output": True,
        "script": str(PANELS / "plot_figS6a.R"),
        "cwd": str(PANELS),
        "default_data_dir": str(PATHS["fig6s_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS6a"),
        "siblings": [
            str(PANELS / "panel_common.R"),
            str(PANELS / "package_paths.R"),
        ],
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS6a/fig_ebov_figs6a.png"),
        "output_under_data_dir": "fig_ebov_figs6a.png",
    },
    "FigS6b": {
        "name": "FigS6b",
        "description": "Raw fluorescence bar chart.",
        "supports_custom_data": True,
        "computed_output": True,
        "script": str(PANELS / "plot_figs6b.py"),
        "cwd": str(PANELS),
        "siblings": [
            str(PANELS / "figs6_common.py"),
        ],
        "default_data_dir": str(PATHS["fig6s_cell_data_dir"]),
        "default_output_dir": str(DEFAULT_OUTPUT_ROOT / "FigS6b"),
        "path_replacements": {
            str(PATHS["fig6s_cell_data_dir"]): "{DATA_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "FigS6b"): "{OUTPUT_DIR}",
            str(DEFAULT_OUTPUT_ROOT / "FigS6"): "{OUTPUT_DIR}",
        },
        "output": str(DEFAULT_OUTPUT_ROOT / "FigS6b/fig_ebov_figs6b.png"),
        "output_under_data_dir": "fig_ebov_figs6b.png",
    },
}

# Command index by figure.
FIGURE_GROUPS: list[tuple[str, list[str]]] = [
    ("Figure S1", ["FigS1a", "FigS1b", "FigS1c", "FigS1d"]),
    ("Figure 2", ["Fig2a", "Fig2b", "Fig2c", "Fig2d", "Fig2e", "Fig2f"]),
    ("Figure S2", ["FigS2a", "FigS2b", "FigS2c"]),
    (
        "Figure 3",
        [
            "Fig3a", "Fig3b", "Fig3c", "Fig3d", "Fig3e", "Fig3f",
            "Fig3g", "Fig3h", "Fig3i", "Fig3j", "Fig3k", "Fig3l",
        ],
    ),
    ("Figure S3", ["FigS3a", "FigS3b", "FigS3c", "FigS3d", "FigS3e"]),
    ("Figure 4", ["Fig4a", "Fig4b", "Fig4c"]),
    ("Figure 5", ["Fig5a", "Fig5b", "Fig5c", "Fig5d", "Fig5e"]),
    ("Figure S4", ["FigS4a", "FigS4b", "FigS4c", "FigS4d"]),
    (
        "Figure S5",
        ["FigS5a", "FigS5b", "FigS5c", "FigS5d", "FigS5e", "FigS5f"],
    ),
    ("Figure 6", ["Fig6b", "Fig6c", "Fig6d", "Fig6e"]),
    ("Figure S6", ["FigS6a", "FigS6b"]),
]


def resolve_recipe(name: str) -> dict:
    """Return a concrete recipe, expanding ``steps: "FigX"`` aliases."""
    if name not in RECIPES:
        raise KeyError(f"Unknown sub-figure: {name}. Run `list` to see available recipes.")
    recipe = RECIPES[name].copy()
    steps = recipe.get("steps")
    if isinstance(steps, str):
        parent = RECIPES[steps].copy()
        parent["name"] = name
        parent["description"] = recipe.get("description", parent["description"])
        parent["output"] = recipe.get("output", parent["output"])
        return parent
    return recipe


def list_recipes() -> dict[str, dict]:
    """Return all canonical sub-figure recipes with one-line descriptions."""
    return {
        name: {"description": rec["description"], "output": rec["output"]}
        for name, rec in RECIPES.items()
        if not name.startswith("_")
    }


def list_figure_groups() -> list[tuple[str, list[str]]]:
    """Return (figure label, recipe names) in figure order."""
    known = set(list_recipes())
    return [
        (title, [name for name in names if name in known])
        for title, names in FIGURE_GROUPS
    ]
