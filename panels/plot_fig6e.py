#!/usr/bin/env python3
"""Generate Figure 6e: dose-response curve."""
from __future__ import annotations

import fig6_common as c


def main() -> None:
    fig = c.plot_dose_response()
    c.OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = c.OUT_DIR / "fig_ebov_fig6e"
    # Vector PDF from the Matplotlib figure. save_panel() wraps a raster image.
    fig.savefig(out.with_suffix(".pdf"), format="pdf", bbox_inches="tight", pad_inches=0.01)
    panel = c.fig_to_image(fig)
    panel.save(out.with_suffix(".png"), dpi=(c.DPI, c.DPI))
    print(f"wrote {out.with_suffix('.pdf')} (vector) and {out.with_suffix('.png')} {panel.size}")


if __name__ == "__main__":
    main()
