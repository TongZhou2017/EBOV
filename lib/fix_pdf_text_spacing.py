#!/usr/bin/env python3
"""Drop per-glyph TJ spacing noise in cairo_pdf / rsvg PDFs.

cairo_pdf and rsvg write each Latin letter with a TJ adjustment. At 5–7 pt
those numbers (~30–130 thousandths of an em) are rounding noise, so words
look tracked apart. Adjustments of 150/1000 em or more are real cursor
moves and are kept.

Monospace runs (NimbusMono / Courier / *Mono*) are left untouched: rsvg
merges column-aligned geom_text into one TJ string, and those small
adjustments are the column grid.
"""

import sys

from pypdf import PdfWriter
from pypdf.generic import ContentStream, DecodedStreamObject, NumberObject

KEEP_AT_LEAST = 150
MONO_MARKERS = (
    "nimbusmono",
    "courier",
    "dejavusansmono",
    "liberationmono",
    "liberation mono",
)


def is_mono_basefont(name: str) -> bool:
    lower = name.lower()
    if "mono" in lower:
        return True
    return any(marker in lower for marker in MONO_MARKERS)


def mono_font_ids(page) -> set[str]:
    resources = page.get("/Resources")
    if resources is None:
        return set()
    fonts = resources.get("/Font")
    if fonts is None:
        return set()
    names = set()
    for key, val in fonts.get_object().items():
        base = str(val.get_object().get("/BaseFont") or "")
        if is_mono_basefont(base):
            names.add(str(key))
    return names


def fix_stream(contents, reader, skip_fonts: set[str]) -> bytes:
    stream = ContentStream(contents, reader)
    current = None
    for operands, operator in stream.operations:
        if operator == b"Tf" and operands:
            current = str(operands[0])
            continue
        if operator != b"TJ" or not operands:
            continue
        if current in skip_fonts:
            continue
        array = operands[0]
        for index, item in enumerate(array):
            if isinstance(item, (int, float)) and abs(item) < KEEP_AT_LEAST:
                array[index] = NumberObject(0)
    stream._data = b""
    return stream.get_data()


def fix_pdf(path: str) -> None:
    writer = PdfWriter(clone_from=path)
    for page in writer.pages:
        contents = page.get_contents()
        if contents is None:
            continue
        fixed = DecodedStreamObject()
        fixed.set_data(fix_stream(contents, writer, mono_font_ids(page)))
        page.replace_contents(fixed)
    with open(path, "wb") as handle:
        writer.write(handle)


def main() -> None:
    if len(sys.argv) < 2:
        raise SystemExit("usage: fix_pdf_text_spacing.py FILE.pdf ...")
    for path in sys.argv[1:]:
        fix_pdf(path)
        print("fixed", path)


if __name__ == "__main__":
    main()
