"""Shared utilities for Figure 4a (genome-wide transcriptome map).

This module exposes ``build_fig4a`` so that the standalone panel script can
render only panel a. Stitch SVGs are read from ``data/Fig4/stitch``.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageColor, ImageDraw, ImageFont

_HERE = Path(__file__).resolve().parent
_PACKAGE_ROOT = _HERE.parent

def _default_fig4_root() -> Path:
    env = os.environ.get("EBOV_FIG_DATA_DIR") or os.environ.get("EBOV_DATA_DIR")
    if env:
        return Path(env)
    return _PACKAGE_ROOT / "data" / "Fig4"


DEFAULT_DATA_ROOT = _default_fig4_root()
ROOT: Path = DEFAULT_DATA_ROOT


def _fig4_stitch_dir(root: Path) -> Path:
    for cand in (
        root / "stitch",
        root / "figs/mrna_mea_nol1/human_stitch",
    ):
        if cand.is_dir():
            return cand
    return root / "stitch"


FIGS: Path = _fig4_stitch_dir(ROOT)
WORK: Path = ROOT / "work"
def _cairosvg_cmd() -> list[str]:
    env = os.environ.get("CAIROSVG_BIN", "").strip()
    if env:
        return [env]
    found = shutil.which("cairosvg")
    if found:
        return [found]
    return [sys.executable, "-m", "cairosvg"]

GENE_ORDER = ["leader", "NP", "VP35", "VP40", "GP", "VP30", "VP24", "L", "trailer"]
N_ROWS = 8
GUTTER_SVG = 70.0
WRAP_GAP_SVG = 90.0
WRAP_LEAD_SVG = 42.0
MIN_KEEP = 420.0
MIN_GENE_START = 700.0
MIN_SAFE_RUN = 80.0
SAFE_EDGE = 36.0
UNSAFE_PAD = 20.0
MAX_DEV = 16.0
PNG_INSET_PX = 3

PAGE_W_MM = 183.0
DPI = 600
MARGIN_MM = 2.8
ROW_GAP_MM = 0.45
LABEL_H_MM = 2.6
# After row i (0-based), pull the next row up by this fraction of the
# axis-to-axis spacing. Pair 2-3 is left unchanged.
TIGHTEN_AFTER = [0.20, 0.0, 0.10, 0.25, 0.25, 0.20, 0.20]
LEGEND_ROW = 4

HOT_BAND = "#7DCEA0"
COL_START = "#1b8a3a"
COL_STOP = "#e67e22"
COL_BP = "#7167f9"
COL_SHAPE = [
    ("> 0.7", "#B61D22"),
    ("0.5–0.7", "#ED9616"),
    ("0.3–0.5", "#194399"),
    ("≤ 0.3", "#040000"),
    ("No data", "#828282"),
]
COL_PART = [
    ("5'UTR", "#AED6F1"),
    ("CDS", "#F9E79F"),
    ("3'UTR", "#D7BDE2"),
]
INK = "#222222"
UTR_FILLS = {"#AED6F1", "#D7BDE2"}
UTR_BAND_SCALE = 8.0
UTR_BAND_ALPHA = 97
WHITE_THRESH = 248
LINE_RE = re.compile(r"<line\b[^/]*/>")
CIRCLE_RE = re.compile(r"<circle\b[^>]*>")
RECT_RE = re.compile(r"<rect\b[^>]*>")


def mm(x: float) -> int:
    return max(1, int(round(x / 25.4 * DPI)))


def font(size_pt: float, bold: bool = False) -> ImageFont.FreeTypeFont:
    px = max(10, int(round(size_pt / 72.0 * DPI)))
    name = "Arial_Bold.ttf" if bold else "Arial.ttf"
    for path in (
        Path("/usr/share/fonts/truetype/msttcorefonts") / name,
        Path("/usr/share/fonts/truetype/dejavu")
        / ("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"),
    ):
        if path.is_file():
            return ImageFont.truetype(str(path), size=px)
    return ImageFont.load_default()


def source_svg(gene: str) -> Path:
    hs = FIGS / ("%s_full_pm_hotspot.svg" % gene)
    if hs.is_file():
        return hs
    src = FIGS / ("%s_full.svg" % gene)
    if not src.is_file():
        raise SystemExit("missing stitch SVG for %s" % gene)
    return src


def viewbox(svg_text: str) -> tuple[float, float, float, float]:
    m = re.search(r'viewBox="([^"]+)"', svg_text)
    if not m:
        raise SystemExit("no viewBox")
    x, y, w, h = (float(v) for v in m.group(1).split())
    return x, y, w, h


def _num(tag: str, key: str) -> float | None:
    m = re.search(r'%s="([-\d.]+)"' % key, tag)
    return float(m.group(1)) if m else None


def parse_geom(
    svg_text: str,
) -> tuple[list[tuple[float, float, float]], list[tuple[float, float, float, float]]]:
    circles = []
    for m in CIRCLE_RE.finditer(svg_text):
        tag = m.group(0)
        cx, cy, r = _num(tag, "cx"), _num(tag, "cy"), _num(tag, "r")
        if None in (cx, cy, r):
            continue
        if r > 6.5:
            continue
        circles.append((cx, cy, r))
    lines = []
    for m in LINE_RE.finditer(svg_text):
        tag = m.group(0)
        x1, y1, x2, y2 = _num(tag, "x1"), _num(tag, "y1"), _num(tag, "x2"), _num(tag, "y2")
        if None in (x1, y1, x2, y2):
            continue
        lines.append((x1, y1, x2, y2))
    return circles, lines


def axis_y(lines: list[tuple[float, float, float, float]], vb: tuple[float, float, float, float]) -> float:
    best_len = -1.0
    best_y = None
    for x1, y1, x2, y2 in lines:
        if abs(y2 - y1) > 1.5:
            continue
        span = abs(x2 - x1)
        if span > best_len:
            best_len = span
            best_y = 0.5 * (y1 + y2)
    if best_y is None:
        _x, y, _w, h = vb
        return y + 0.55 * h
    return best_y


def merge_intervals(iv: list[list[float]]) -> list[tuple[float, float]]:
    if not iv:
        return []
    iv.sort()
    out = [iv[0]]
    for a, b in iv[1:]:
        if a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def unsafe_intervals(
    circles: list[tuple[float, float, float]],
    lines: list[tuple[float, float, float, float]],
    ay: float,
) -> list[tuple[float, float]]:
    iv: list[list[float]] = []
    for cx, cy, r in circles:
        if abs(cy - ay) > MAX_DEV:
            iv.append([cx - r - UNSAFE_PAD, cx + r + UNSAFE_PAD])
    for x1, y1, x2, y2 in lines:
        if abs(y1 - ay) <= MAX_DEV and abs(y2 - ay) <= MAX_DEV:
            continue
        iv.append([min(x1, x2) - UNSAFE_PAD, max(x1, x2) + UNSAFE_PAD])
    return merge_intervals(iv)


def safe_runs(x0: float, x1: float, unsafe: list[tuple[float, float]]) -> list[tuple[float, float]]:
    runs = []
    cur = x0
    for a, b in unsafe:
        a = max(a, x0)
        b = min(b, x1)
        if b <= a:
            continue
        if a - cur >= MIN_SAFE_RUN:
            runs.append((cur, a))
        cur = max(cur, b)
    if x1 - cur >= MIN_SAFE_RUN:
        runs.append((cur, x1))
    return runs


def cut_in_run(run: tuple[float, float], target: float) -> float:
    a, b = run
    inner_a = a + SAFE_EDGE
    inner_b = b - SAFE_EDGE
    if inner_b <= inner_a:
        return 0.5 * (a + b)
    mid = 0.5 * (a + b)
    if (b - a) >= 140.0:
        return mid
    return min(max(target, inner_a), inner_b)


def pick_cut(
    runs: list[tuple[float, float]],
    target: float,
    lo: float,
    hi: float,
) -> float | None:
    cands = []
    for a, b in runs:
        if b <= lo or a >= hi:
            continue
        cut = cut_in_run((a, b), target)
        if cut < lo or cut > hi:
            continue
        cands.append((abs(cut - target) - 0.18 * (b - a), -(b - a), cut))
    if not cands:
        return None
    cands.sort()
    return cands[0][2]


def seg_extent(
    circles: list[tuple[float, float, float]],
    lines: list[tuple[float, float, float, float]],
    ay: float,
    x0: float,
    x1: float,
) -> tuple[float, float]:
    above = 22.0
    below = 18.0
    pad = 8.0
    for cx, cy, r in circles:
        if cx < x0 - pad or cx > x1 + pad:
            continue
        above = max(above, ay - cy + r + 6.0)
        below = max(below, cy - ay + r + 6.0)
    for xa, ya, xb, yb in lines:
        if max(xa, xb) < x0 - pad or min(xa, xb) > x1 + pad:
            continue
        for y in (ya, yb):
            above = max(above, ay - y + 6.0)
            below = max(below, y - ay + 6.0)
    return above, below


def gene_png(gene: str) -> Path:
    svg = source_svg(gene)
    png = svg.with_suffix(".png")
    if png.is_file():
        return png
    WORK.mkdir(parents=True, exist_ok=True)
    png = WORK / (svg.stem + ".png")
    if png.is_file():
        return png
    cmd = [*_cairosvg_cmd(), str(svg), "-o", str(png)]
    try:
        subprocess.run(cmd, check=True)
    except (OSError, subprocess.CalledProcessError) as exc:
        raise SystemExit(
            "missing stitch PNG for %s; convert %s with cairosvg" % (gene, svg)
        ) from exc
    return png


def white_to_transparent(im: Image.Image, thresh: int = WHITE_THRESH) -> Image.Image:
    arr = np.array(im.convert("RGBA"))
    white = (arr[:, :, 0] >= thresh) & (arr[:, :, 1] >= thresh) & (arr[:, :, 2] >= thresh)
    arr[:, :, 3] = np.where(white, 0, arr[:, :, 3])
    return Image.fromarray(arr)


def parse_utr_bands(svg_text: str) -> list[dict]:
    out = []
    for m in RECT_RE.finditer(svg_text):
        tag = m.group(0)
        fill = re.search(r'fill="([^"]+)"', tag)
        if not fill or fill.group(1).upper() not in UTR_FILLS:
            continue
        x, ww, hh = _num(tag, "x"), _num(tag, "width"), _num(tag, "height")
        if None in (x, ww, hh):
            continue
        out.append({"x": x, "w": ww, "h": hh, "fill": fill.group(1)})
    return out


def load_gene_raster(gene: str) -> Image.Image:
    im = Image.open(gene_png(gene)).convert("RGBA")
    w, h = im.size
    inset = PNG_INSET_PX
    if w > 2 * inset and h > 2 * inset:
        im = im.crop((inset, inset, w - inset, h - inset))
    return white_to_transparent(im)


def crop_from_full(
    im: Image.Image,
    vb: tuple[float, float, float, float],
    sx: float,
    sw: float,
    y0: float,
    y1: float,
    out_w: int,
    out_h: int,
) -> Image.Image:
    vx, vy, vw, vh = vb
    pw, ph = im.size
    x0 = int(round((sx - vx) * pw / vw))
    x1 = int(round((sx + sw - vx) * pw / vw))
    py0 = int(round((y0 - vy) * ph / vh))
    py1 = int(round((y1 - vy) * ph / vh))
    x0 = max(0, min(pw - 1, x0))
    x1 = max(x0 + 1, min(pw, x1))
    py0 = max(0, min(ph - 1, py0))
    py1 = max(py0 + 1, min(ph, py1))
    crop = im.crop((x0, py0, x1, py1))
    return crop.resize((max(8, out_w), max(8, out_h)), Image.Resampling.LANCZOS)


def plan_rows(genes: list[dict], target: float) -> list[list[dict]]:
    rows: list[list[dict]] = []
    cur: list[dict] = []
    used = 0.0
    slack = max(700.0, 0.16 * target)

    def flush() -> None:
        nonlocal cur, used
        if cur:
            rows.append(cur)
        cur = []
        used = 0.0

    def add_gap(width: float, why: str) -> None:
        nonlocal used
        cur.append({"kind": "gap", "w": width, "why": why})
        used += width

    def add_seg(g: dict, xs: float, take: float, gene_start: bool) -> None:
        nonlocal used
        above, below = seg_extent(g["circles"], g["lines"], g["axis"], xs, xs + take)
        cur.append(
            {
                "kind": "seg",
                "gene": g["name"],
                "x": xs,
                "axis": g["axis"],
                "w": take,
                "above": above,
                "below": below,
                "gene_start": gene_start,
            }
        )
        used += take

    for gi, g in enumerate(genes):
        pos = g["x"]
        end = g["x"] + g["w"]
        first = True
        while pos < end - 0.5:
            remain = end - pos
            space = target - used
            if used > 0 and space < MIN_KEEP and remain > space:
                add_gap(WRAP_GAP_SVG, "wrap")
                flush()
                add_gap(WRAP_LEAD_SVG, "wrap_lead")
                space = target - used
            last_gene = gi == len(genes) - 1
            if remain <= max(space, 1.0) + 1.0 or (
                last_gene and remain - max(space, 0.0) < 0.42 * target
            ):
                add_seg(g, pos, remain, first)
                pos = end
                first = False
                break
            lo = pos + MIN_KEEP
            hi = min(end - MIN_KEEP * 0.35, pos + space + slack)
            if hi <= lo:
                add_seg(g, pos, remain, first)
                pos = end
                first = False
                break
            target_x = min(end, pos + max(space, MIN_KEEP))
            cut = pick_cut(g["runs"], target_x, lo, hi)
            if cut is None:
                cut = pick_cut(g["runs"], target_x, lo, end - 8.0)
            if cut is None or cut <= pos + 8.0:
                add_seg(g, pos, remain, first)
                pos = end
                first = False
                break
            add_seg(g, pos, cut - pos, first)
            add_gap(WRAP_GAP_SVG, "wrap")
            flush()
            add_gap(WRAP_LEAD_SVG, "wrap_lead")
            pos = cut
            first = False
        if gi < len(genes) - 1:
            if used > 0 and target - used < GUTTER_SVG + MIN_GENE_START:
                flush()
            elif used > 0:
                add_gap(GUTTER_SVG, "gene")
    if cur:
        rows.append(cur)
    if len(rows) >= 2:
        last_w = sum(s["w"] for s in rows[-1] if s.get("kind") == "seg")
        if last_w < 0.42 * target:
            prev = rows[-2]
            last = rows[-1]
            while prev and prev[-1].get("kind") == "gap":
                prev.pop()
            while last and last[0].get("kind") == "gap":
                last.pop()
            if last:
                prev.append({"kind": "gap", "w": GUTTER_SVG, "why": "merge"})
                prev.extend(last)
            rows.pop()
    return rows


def draw_swatch(
    draw: ImageDraw.ImageDraw, kind: str, col: str, sx: int, cy: int, sw: int
) -> None:
    r = max(3, int(round(sw * 0.38)))
    if kind == "band":
        draw.line((sx, cy, sx + sw, cy), fill=col, width=max(3, int(round(sw * 0.42))))
    elif kind == "ring":
        draw.ellipse(
            (sx + sw / 2 - r, cy - r, sx + sw / 2 + r, cy + r),
            outline=col,
            width=max(2, mm(0.22)),
        )
    elif kind == "line":
        draw.line((sx, cy, sx + sw, cy), fill=col, width=max(2, mm(0.32)))
    elif kind == "dot":
        draw.ellipse(
            (sx + sw / 2 - r, cy - r, sx + sw / 2 + r, cy + r),
            fill=col,
            outline=col,
        )
    else:
        bh = max(3, int(round(sw * 0.32)))
        draw.rectangle((sx, cy - bh, sx + sw, cy + bh), fill=col, outline="#888888", width=1)


def measure(draw: ImageDraw.ImageDraw, text: str, fnt: ImageFont.FreeTypeFont) -> tuple[int, int]:
    box = draw.textbbox((0, 0), text, font=fnt)
    return box[2] - box[0], box[3] - box[1]


def legend_groups() -> list[tuple[str, list[tuple[str, str, str]]]]:
    return [
        (
            "Marks",
            [
                ("band", "Plus/minus hotspot", HOT_BAND),
                ("ring", "Start codon", COL_START),
                ("ring", "Stop codon", COL_STOP),
                ("line", "Pairing probability", COL_BP),
            ],
        ),
        ("SHAPE", [("dot", lab, col) for lab, col in COL_SHAPE]),
        ("Region", [("box", lab, col) for lab, col in COL_PART]),
    ]


def draw_legend(canvas: Image.Image, x: int, y: int, w: int, h: int) -> None:
    draw = ImageDraw.Draw(canvas)
    groups = legend_groups()
    n_lines = sum(1 + len(items) for _t, items in groups)
    pad = mm(1.1)
    inner_h = max(n_lines, h - 2 * pad)
    line_h = inner_h / float(n_lines)
    sw = max(mm(2.2), min(mm(3.0), int(line_h * 0.55)))
    f_head = font(5.2, bold=True)
    f_item = font(4.8)
    cy = y + pad + line_h * 0.5
    for title, items in groups:
        draw.text((x + pad, cy - mm(1.0)), title, font=f_head, fill=INK)
        cy += line_h
        for kind, lab, col in items:
            draw_swatch(draw, kind, col, x + pad, int(round(cy)), sw)
            draw.text((x + pad + sw + mm(0.8), cy - mm(1.0)), lab, font=f_item, fill=INK)
            cy += line_h


def compose(
    row_ims: list[tuple[Image.Image, list[tuple[int, str]], dict]],
) -> Image.Image:
    page_w = mm(PAGE_W_MM)
    margin = mm(MARGIN_MM)
    gap = mm(ROW_GAP_MM)
    f_lab = font(6.4, bold=True)
    label_h = mm(LABEL_H_MM)

    ys: list[int] = []
    y = margin
    for i, (im, _labels, meta) in enumerate(row_ims):
        ys.append(y)
        y += label_h + im.height + gap
        if i < len(row_ims) - 1:
            frac = TIGHTEN_AFTER[i] if i < len(TIGHTEN_AFTER) else 0.0
            nxt = row_ims[i + 1][2]
            spacing = meta["below_px"] + label_h + gap + nxt["above_px"]
            y -= int(round(max(0.0, spacing) * frac))
    page_h = ys[-1] + label_h + row_ims[-1][0].height + margin

    canvas = Image.new("RGBA", (page_w, page_h), (255, 255, 255, 255))
    bands = Image.new("RGBA", (page_w, page_h), (0, 0, 0, 0))
    bdraw = ImageDraw.Draw(bands)
    for i, (im, _labels, meta) in enumerate(row_ims):
        axis_y = ys[i] + label_h + meta["above_px"]
        half = int(round(meta.get("utr_half_px", 0.0)))
        if half <= 0:
            continue
        for x0, bw, col in meta.get("utr_bands", []):
            rgb = ImageColor.getrgb(col)
            bdraw.rectangle(
                (margin + int(x0), axis_y - half, margin + int(x0 + bw), axis_y + half),
                fill=rgb + (UTR_BAND_ALPHA,),
            )
    canvas = Image.alpha_composite(canvas, bands)
    draw = ImageDraw.Draw(canvas)
    for i, (im, labels, meta) in enumerate(row_ims):
        y = ys[i]
        prev_end = margin
        for x0, name in labels:
            tw = draw.textbbox((0, 0), name, font=f_lab)[2]
            tx = margin + x0
            if tx < prev_end + mm(1.0):
                tx = prev_end + mm(1.0)
            draw.text((tx, y), name, font=f_lab, fill=INK)
            prev_end = tx + tw
        canvas.paste(im, (margin, y + label_h), im)
        if i == LEGEND_ROW:
            lw = mm(21.5)
            lh = max(im.height - mm(1.0), mm(34))
            lx = page_w - margin - lw - mm(0.6)
            ly = y + label_h + mm(0.5)
            draw_legend(canvas, lx, ly, lw, lh)
    return canvas.convert("RGB")


def render_row(
    segs: list[dict],
    rasters: dict[str, tuple[Image.Image, tuple[float, float, float, float]]],
    bands_by_gene: dict[str, list[dict]],
    px_per_svg: float,
    row_i: int,
) -> tuple[Image.Image, list[tuple[int, str]], dict]:
    row_above = max(
        (s.get("above", 24.0) for s in segs if s.get("kind") == "seg"), default=24.0
    )
    row_below = max(
        (s.get("below", 18.0) for s in segs if s.get("kind") == "seg"), default=18.0
    )
    h_px = max(8, int(round((row_above + row_below) * px_per_svg)))
    axis_px = int(round(row_above * px_per_svg))
    parts = []
    labels = []
    trailer_box = None
    utr_bands: list[tuple[float, float, str]] = []
    band_h = 36.0
    x_px = 0
    for seg in segs:
        if seg["kind"] == "gap":
            x_px += max(1, int(round(seg["w"] * px_per_svg)))
            continue
        full, vb = rasters[seg["gene"]]
        w_px = max(8, int(round(seg["w"] * px_per_svg)))
        y0 = seg["axis"] - seg["above"]
        y1 = seg["axis"] + seg["below"]
        out_h = max(8, int(round((seg["above"] + seg["below"]) * px_per_svg)))
        im = crop_from_full(full, vb, seg["x"], seg["w"], y0, y1, w_px, out_h)
        paste_y = axis_px - int(round(seg["above"] * px_per_svg))
        parts.append((x_px, paste_y, im))
        for band in bands_by_gene.get(seg["gene"], []):
            a = max(band["x"], seg["x"])
            b = min(band["x"] + band["w"], seg["x"] + seg["w"])
            if b <= a:
                continue
            band_h = max(band_h, band["h"])
            utr_bands.append(
                (
                    x_px + (a - seg["x"]) * px_per_svg,
                    (b - a) * px_per_svg,
                    band["fill"],
                )
            )
        if seg["gene_start"]:
            labels.append((x_px, seg["gene"]))
        if seg["gene"] == "trailer":
            trailer_box = (x_px, paste_y, im.width, im.height)
        x_px += im.width
        print(
            "[seg] row=%d %s svg=%.0f+%.0f above=%.0f below=%.0f png=%dx%d"
            % (
                row_i,
                seg["gene"],
                seg["x"],
                seg["w"],
                seg["above"],
                seg["below"],
                im.width,
                im.height,
            ),
            flush=True,
        )
    row = Image.new("RGBA", (max(x_px, 8), h_px), (255, 255, 255, 0))
    for x0, y0, im in parts:
        row.paste(im, (x0, max(0, y0)), im)
    return (
        row,
        labels,
        {
            "above_px": axis_px,
            "axis_px": axis_px,
            "below_px": h_px - axis_px,
            "trailer": trailer_box,
            "utr_bands": utr_bands,
            "utr_half_px": 0.5 * band_h * UTR_BAND_SCALE * px_per_svg,
        },
    )


def xml_escape(text: str) -> str:
    return (
        text.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def svg_inner(svg_text: str, prefix: str) -> str:
    body = re.sub(r"<\?xml[^>]*\?>", "", svg_text)
    body = re.sub(r"<svg\b[^>]*>", "", body, count=1)
    body = re.sub(r"</svg>\s*$", "", body)
    body = re.sub(r'<rect\b[^>]*white-bg[^/]*/>', "", body)
    ids = set(re.findall(r'\bid="([^"]+)"', body))
    for ident in sorted(ids, key=len, reverse=True):
        body = body.replace('id="%s"' % ident, 'id="%s%s"' % (prefix, ident))
        body = body.replace("url(#%s)" % ident, "url(#%s%s)" % (prefix, ident))
        body = body.replace('href="#%s"' % ident, 'href="#%s%s"' % (prefix, ident))
        body = body.replace(
            'xlink:href="#%s"' % ident, 'xlink:href="#%s%s"' % (prefix, ident)
        )
    return body


def layout_row(
    segs: list[dict],
    bands_by_gene: dict[str, list[dict]],
    px_per_svg: float,
) -> dict:
    row_above = max(
        (s.get("above", 24.0) for s in segs if s.get("kind") == "seg"), default=24.0
    )
    row_below = max(
        (s.get("below", 18.0) for s in segs if s.get("kind") == "seg"), default=18.0
    )
    h_px = max(8, int(round((row_above + row_below) * px_per_svg)))
    axis_px = int(round(row_above * px_per_svg))
    items = []
    labels = []
    utr_bands: list[tuple[float, float, str]] = []
    band_h = 36.0
    x_px = 0.0
    for seg in segs:
        if seg["kind"] == "gap":
            x_px += max(1, int(round(seg["w"] * px_per_svg)))
            continue
        w_px = max(8, int(round(seg["w"] * px_per_svg)))
        rec = dict(seg)
        rec["x_px"] = x_px
        rec["w_px"] = w_px
        items.append(rec)
        for band in bands_by_gene.get(seg["gene"], []):
            a = max(band["x"], seg["x"])
            b = min(band["x"] + band["w"], seg["x"] + seg["w"])
            if b <= a:
                continue
            band_h = max(band_h, band["h"])
            utr_bands.append(
                (x_px + (a - seg["x"]) * px_per_svg, (b - a) * px_per_svg, band["fill"])
            )
        if seg["gene_start"]:
            labels.append((int(x_px), seg["gene"]))
        x_px += w_px
    return {
        "items": items,
        "labels": labels,
        "width": x_px,
        "height": h_px,
        "above_px": axis_px,
        "below_px": h_px - axis_px,
        "row_above": row_above,
        "row_below": row_below,
        "utr_bands": utr_bands,
        "utr_half_px": 0.5 * band_h * UTR_BAND_SCALE * px_per_svg,
    }


def stack_ys(layouts: list[dict]) -> tuple[list[int], int]:
    margin = mm(MARGIN_MM)
    gap = mm(ROW_GAP_MM)
    label_h = mm(LABEL_H_MM)
    ys: list[int] = []
    y = margin
    for i, lay in enumerate(layouts):
        ys.append(y)
        y += label_h + lay["height"] + gap
        if i < len(layouts) - 1:
            frac = TIGHTEN_AFTER[i] if i < len(TIGHTEN_AFTER) else 0.0
            nxt = layouts[i + 1]
            spacing = lay["below_px"] + label_h + gap + nxt["above_px"]
            y -= int(round(max(0.0, spacing) * frac))
    page_h = ys[-1] + label_h + layouts[-1]["height"] + margin
    return ys, page_h


def legend_svg(x: float, y: float, w: float, h: float) -> str:
    groups = legend_groups()
    n_lines = sum(1 + len(items) for _t, items in groups)
    pad = mm(1.1)
    line_h = max(n_lines, h - 2 * pad) / float(n_lines)
    sw = max(mm(2.2), min(mm(3.0), int(line_h * 0.55)))
    r = max(3, int(round(sw * 0.38)))
    head_px = 5.2 / 72.0 * DPI
    item_px = 4.8 / 72.0 * DPI
    parts = ['<g id="legend">']
    cy = y + pad + line_h * 0.5
    for title, items in groups:
        parts.append(
            '<text x="%.2f" y="%.2f" font-family="Arial" font-size="%.2f" font-weight="700" fill="%s">%s</text>'
            % (x + pad, cy + item_px * 0.35, head_px, INK, xml_escape(title))
        )
        cy += line_h
        for kind, lab, col in items:
            sx = x + pad
            if kind == "band":
                parts.append(
                    '<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="%.2f" stroke-linecap="round"/>'
                    % (sx, cy, sx + sw, cy, col, max(3, sw * 0.42))
                )
            elif kind == "ring":
                parts.append(
                    '<circle cx="%.2f" cy="%.2f" r="%.2f" fill="none" stroke="%s" stroke-width="%.2f"/>'
                    % (sx + sw / 2, cy, r, col, max(2, mm(0.22)))
                )
            elif kind == "line":
                parts.append(
                    '<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" stroke="%s" stroke-width="%.2f"/>'
                    % (sx, cy, sx + sw, cy, col, max(2, mm(0.32)))
                )
            elif kind == "dot":
                parts.append(
                    '<circle cx="%.2f" cy="%.2f" r="%.2f" fill="%s" stroke="%s"/>'
                    % (sx + sw / 2, cy, r, col, col)
                )
            else:
                bh = max(3, int(round(sw * 0.32)))
                parts.append(
                    '<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s" stroke="#888888" stroke-width="1"/>'
                    % (sx, cy - bh, sw, 2 * bh, col)
                )
            parts.append(
                '<text x="%.2f" y="%.2f" font-family="Arial" font-size="%.2f" fill="%s">%s</text>'
                % (sx + sw + mm(0.8), cy + item_px * 0.35, item_px, INK, xml_escape(lab))
            )
            cy += line_h
    parts.append("</g>")
    return "\n".join(parts)


def write_vector_svg(
    dest: Path,
    genes: list[dict],
    layouts: list[dict],
    ys: list[int],
    page_w: int,
    page_h: int,
    px_per_svg: float,
) -> None:
    margin = mm(MARGIN_MM)
    label_h = mm(LABEL_H_MM)
    lab_px = 6.4 / 72.0 * DPI
    page_h_mm = page_h / float(DPI) * 25.4
    parts = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
        'width="%.3fmm" height="%.3fmm" viewBox="0 0 %d %d">'
        % (PAGE_W_MM, page_h_mm, page_w, page_h),
        '<rect id="page-white-bg" width="%d" height="%d" fill="#ffffff"/>' % (page_w, page_h),
        "<defs>",
    ]
    for g in genes:
        parts.append('<g id="gene-%s">' % g["name"])
        parts.append(g["inner"])
        parts.append("</g>")
    clip_ids: list[list[str]] = []
    for i, lay in enumerate(layouts):
        row_clips = []
        for j, item in enumerate(lay["items"]):
            cid = "clip-r%02d-s%02d" % (i, j)
            parts.append(
                '<clipPath id="%s" clipPathUnits="userSpaceOnUse">'
                '<rect x="%.4f" y="%.4f" width="%.4f" height="%.4f"/>'
                "</clipPath>"
                % (
                    cid,
                    item["x"],
                    item["axis"] - lay["row_above"],
                    item["w"],
                    lay["row_above"] + lay["row_below"],
                )
            )
            row_clips.append(cid)
        clip_ids.append(row_clips)
    parts.append("</defs>")
    for i, lay in enumerate(layouts):
        y = ys[i]
        axis_y = y + label_h + lay["above_px"]
        half = int(round(lay.get("utr_half_px", 0.0)))
        if half > 0:
            for x0, bw, col in lay.get("utr_bands", []):
                parts.append(
                    '<rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" fill="%s" fill-opacity="%.3f"/>'
                    % (
                        margin + x0,
                        axis_y - half,
                        bw,
                        2 * half,
                        col,
                        UTR_BAND_ALPHA / 255.0,
                    )
                )
        prev_end = float(margin)
        for x0, name in lay["labels"]:
            tx = margin + x0
            if tx < prev_end + mm(1.0):
                tx = prev_end + mm(1.0)
            parts.append(
                '<text x="%.2f" y="%.2f" font-family="Arial" font-size="%.2f" font-weight="700" fill="%s">%s</text>'
                % (tx, y + lab_px * 0.85, lab_px, INK, xml_escape(name))
            )
            prev_end = tx + lab_px * max(len(name), 1) * 0.55
        for item, cid in zip(lay["items"], clip_ids[i]):
            scale = px_per_svg
            tx = margin + item["x_px"] - item["x"] * scale
            ty = (y + label_h) - (item["axis"] - lay["row_above"]) * scale
            parts.append('<g transform="translate(%.4f %.4f) scale(%.6f)">' % (tx, ty, scale))
            parts.append('<g clip-path="url(#%s)">' % cid)
            parts.append(
                '<use href="#gene-%s" xlink:href="#gene-%s"/>' % (item["gene"], item["gene"])
            )
            parts.append("</g></g>")
        if i == LEGEND_ROW:
            lw = mm(21.5)
            lh = max(lay["height"] - mm(1.0), mm(34))
            lx = page_w - margin - lw - mm(0.6)
            ly = y + label_h + mm(0.5)
            parts.append(legend_svg(lx, ly, lw, lh))
    parts.append("</svg>")
    dest.write_text("\n".join(parts), encoding="utf-8")


def export_vector_pdf(svg_path: Path, pdf_path: Path) -> None:
    cmd = _cairosvg_cmd()
    try:
        subprocess.run([*cmd, str(svg_path), "-o", str(pdf_path)], check=True)
    except (OSError, subprocess.CalledProcessError) as exc:
        raise SystemExit("cairosvg not found: %s" % " ".join(cmd)) from exc


def _configure_paths(data_root: Path | None = None) -> Path:
    """Return the resolved data root and update module-level path variables."""
    global ROOT, FIGS, WORK
    root = data_root or _default_fig4_root()
    ROOT = root
    FIGS = _fig4_stitch_dir(root)
    WORK = root / "work"
    return root


def build_fig4a(data_root: Path | None = None) -> Image.Image:
    """Render the genome-wide transcriptome structure map and return the raster."""
    root = _configure_paths(data_root)
    WORK.mkdir(parents=True, exist_ok=True)
    genes = []
    for name in GENE_ORDER:
        text = source_svg(name).read_text(encoding="utf-8")
        vb = viewbox(text)
        circles, lines = parse_geom(text)
        ay = axis_y(lines, vb)
        x, y, w, h = vb
        runs = safe_runs(x, x + w, unsafe_intervals(circles, lines, ay))
        genes.append(
            {
                "name": name,
                "x": x,
                "y": y,
                "w": w,
                "h": h,
                "axis": ay,
                "circles": circles,
                "lines": lines,
                "runs": runs,
                "utr_bands": parse_utr_bands(text),
                "inner": svg_inner(text, "g%s-" % name),
            }
        )
        print(
            "[gene] %s w=%.0f axis=%.1f safe_runs=%d" % (name, w, ay, len(runs)),
            flush=True,
        )
    total = sum(g["w"] for g in genes) + GUTTER_SVG * (len(genes) - 1)
    target = total / float(N_ROWS)
    rows = plan_rows(genes, target)
    widths = [sum(s["w"] for s in row) for row in rows]
    row_svg = max(widths) if widths else target
    page_w_px = mm(PAGE_W_MM) - 2 * mm(MARGIN_MM)
    px_per_svg = page_w_px / row_svg
    print(
        "[plan] rows=%d target=%.0f max_row=%.0f scale=%.4f widths=%s"
        % (len(rows), target, row_svg, px_per_svg, [int(v) for v in widths]),
        flush=True,
    )
    rasters: dict[str, tuple[Image.Image, tuple[float, float, float, float]]] = {}
    for g in genes:
        rasters[g["name"]] = (load_gene_raster(g["name"]), (g["x"], g["y"], g["w"], g["h"]))
    bands_by_gene = {g["name"]: g["utr_bands"] for g in genes}
    layouts = [layout_row(segs, bands_by_gene, px_per_svg) for segs in rows]
    ys, page_h = stack_ys(layouts)
    page_w = mm(PAGE_W_MM)
    rendered = [
        render_row(segs, rasters, bands_by_gene, px_per_svg, i) for i, segs in enumerate(rows)
    ]
    canvas = compose(rendered)
    print(
        "[done] fig4a %dx%d rows=%d" % (canvas.width, canvas.height, len(rendered)),
        flush=True,
    )
    return canvas


def save_fig4a(
    panel: Image.Image,
    outdir: Path,
    stem: str = "fig_ebov_fig4a",
    save_vector: bool = False,
) -> Path:
    """Save a rendered Fig4a panel to ``outdir/stem.png``.

    Vector SVG/PDF output is disabled by default because the standalone panel
    contract only requires the PNG file.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    png_path = outdir / (stem + ".png")
    panel.save(png_path, dpi=(DPI, DPI))
    if save_vector:
        # Vector regeneration requires the row layouts; build_fig4a currently
        # returns only the raster.  Re-enable only if the caller regenerates the
        # layouts externally.
        raise NotImplementedError("Vector output is not supported by save_fig4a")
    print("wrote %s %s" % (png_path, panel.size))
    return png_path
