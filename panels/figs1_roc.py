#!/usr/bin/env python3
"""Compute Figure S1 rRNA ROC tables from SHAPE .out, accessibility, and .dot.

Each run reads four in-vivo calcSHAPE profiles, the human 18S/28S accessibility
tables, and the standard human_small / human_large dot-bracket files. High
SHAPE is treated as unpaired. Site filters:

- 18S: keep if accessibility is NULL or >3, and drop 0-based positions 800–920
- 28S: keep if accessibility is present and >3
"""
from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path

import numpy as np
from sklearn.metrics import auc as sklearn_auc
from sklearn.metrics import roc_curve

SHAPE_OUT = {
    ("Huh7", "18S"): "huh7_rRNA_invivo_w20_18S.out",
    ("Huh7", "28S"): "huh7_rRNA_invivo_w20_28S.out",
    ("Vero", "18S"): "vero_rRNA_invivo_w20_18S.out",
    ("Vero", "28S"): "vero_rRNA_invivo_w20_28S.out",
}
DOT_FILE = {"18S": "human_small.dot", "28S": "human_large.dot"}
ACC_FILE = {"18S": "human_18S_acc.tsv", "28S": "human_28S_acc.tsv"}
FILTER_RULE = "18S: (acc==NULL or acc>3) and not 800-920; 28S: acc!=NULL and acc>3"
SCORE_DEFINITION = "in vivo calcSHAPE w20; high SHAPE -> unpaired"


def default_data_dir() -> Path:
    env = os.environ.get("EBOV_FIG_DATA_DIR") or os.environ.get("EBOV_DATA_DIR")
    if env:
        return Path(env)
    return Path(__file__).resolve().parent.parent / "data" / "FigS1"


def load_out(path: Path) -> np.ndarray:
    parts = path.read_text().splitlines()[0].split()
    length = int(parts[1])
    scores = parts[3:] if parts[2] == "*" else parts[2:]
    if len(scores) != length:
        raise SystemExit(f"{path.name}: length {length} but {len(scores)} scores")
    return np.array(
        [np.nan if s in {"NULL", "NA", "nan", "NaN"} else float(s) for s in scores]
    )


def load_dot(path: Path) -> str:
    lines = [ln.strip() for ln in path.read_text().splitlines() if ln.strip()]
    if len(lines) < 3:
        raise SystemExit(f"bad dot file: {path.name}")
    return lines[2]


def load_acc(path: Path) -> list:
    acc: list = []
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "acc" not in (reader.fieldnames or []):
            raise SystemExit(f"{path.name}: missing acc column")
        for row in reader:
            value = (row["acc"] or "").strip()
            if value in {"", "NULL", "NA", "None"}:
                acc.append("NULL")
            else:
                acc.append(float(value))
    return acc


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def compute_roc(
    cell: str, rrna: str, scores: np.ndarray, acc: list, structure: str
) -> tuple[list[dict], dict]:
    exclude_gap = rrna == "18S"
    n = min(len(scores), len(acc), len(structure))
    y_true = []
    y_score = []
    for i in range(n):
        shape = scores[i]
        if not np.isfinite(shape):
            continue
        acc_i = acc[i]
        if exclude_gap:
            if not (acc_i == "NULL" or (isinstance(acc_i, (int, float)) and acc_i > 3)):
                continue
            if 800 <= i <= 920:
                continue
        elif acc_i == "NULL" or not (isinstance(acc_i, (int, float)) and acc_i > 3):
            continue
        base = structure[i]
        if base not in ".()":
            continue
        y_true.append(1 if base == "." else 0)
        y_score.append(float(shape))
    fpr, tpr, _ = roc_curve(y_true, y_score)
    roc_auc = float(sklearn_auc(fpr, tpr))
    points = [
        {"cell": cell, "rrna": rrna, "fpr": f"{a:.6f}", "tpr": f"{b:.6f}"}
        for a, b in zip(fpr, tpr)
    ]
    summary = {
        "cell": cell,
        "rrna": rrna,
        "auc": f"{roc_auc:.6f}",
        "n_sites": len(y_true),
        "n_unpaired": int(sum(y_true)),
        "n_paired": int(len(y_true) - sum(y_true)),
        "filter_rule": FILTER_RULE,
        "score_definition": SCORE_DEFINITION,
    }
    return points, summary


def compute_all(data_dir: Path) -> tuple[list[dict], list[dict]]:
    dots = {rrna: load_dot(data_dir / name) for rrna, name in DOT_FILE.items()}
    acc_map = {rrna: load_acc(data_dir / name) for rrna, name in ACC_FILE.items()}
    all_pts: list[dict] = []
    all_sum: list[dict] = []
    for (cell, rrna), name in SHAPE_OUT.items():
        path = data_dir / name
        if not path.is_file():
            raise SystemExit(f"missing SHAPE profile: {name}")
        scores = load_out(path)
        pts, summary = compute_roc(cell, rrna, scores, acc_map[rrna], dots[rrna])
        summary["shape_file"] = name
        all_pts.extend(pts)
        all_sum.append(summary)
        print(f"{cell} {rrna}: AUC={summary['auc']} N={summary['n_sites']}")
    return all_pts, all_sum


def export_roc(data_dir: Path, out_dir: Path) -> None:
    all_pts, all_sum = compute_all(data_dir)
    write_tsv(out_dir / "fig_s1_rrna_roc_points.tsv", all_pts, ["cell", "rrna", "fpr", "tpr"])
    write_tsv(
        out_dir / "fig_s1_rrna_roc_summary.tsv",
        all_sum,
        [
            "cell",
            "rrna",
            "auc",
            "n_sites",
            "n_unpaired",
            "n_paired",
            "filter_rule",
            "score_definition",
            "shape_file",
        ],
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=default_data_dir())
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Directory for ROC tables (default: --data-dir).",
    )
    args = parser.parse_args()
    data_dir = args.data_dir.resolve()
    out_dir = (args.out_dir or data_dir).resolve()
    export_roc(data_dir, out_dir)


if __name__ == "__main__":
    main()
