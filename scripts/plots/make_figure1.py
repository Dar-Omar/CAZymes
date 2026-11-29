#!/usr/bin/env python3
"""
Figure 1: Sankey of CAZymes per habitat (A, plot_sankey.py) beside the world
maps of sampling locations (B, plot_biome_maps.py, stacked maps), as one PNG.

The Sankey is drawn first; the maps are then drawn at the Sankey's height, and
the two images are placed side by side with the panel letters A and B.

Inputs: dbcan_1071/sankey.tsv, dbcan_1071/panel_totals.tsv (make_sankey_tsv.py)
        dbcan_1071/map_points_biome.tsv (map_points_biome.py)
Outputs (in figures/): figure1.png, plus the two panels
        figure1_A_sankey.png and figure1_B_maps.png
"""

import argparse
import subprocess
import sys
from pathlib import Path

from matplotlib import font_manager as fm
from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]                              # .../cazymes


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--height", type=float, default=7.0, help="figure height (inches)")
    ap.add_argument("--sankey-width", type=float, default=3.0, help="Sankey width (inches)")
    ap.add_argument("--legend-width", type=float, default=1.6,
                    help="inches to the right of the maps for their legends")
    ap.add_argument("--fontsize", type=float, default=7.0)
    ap.add_argument("--order", choices=["size", "grouped"], default="size",
                    help="Sankey right column: sorted by size across panels, or grouped by panel")
    ap.add_argument("--left-layout", choices=["spread", "packed"], default="spread",
                    help="Sankey left column: spread over the full height, or packed")
    ap.add_argument("--gap", type=float, default=0.2, help="space between A and B (inches)")
    ap.add_argument("--dpi", type=int, default=300)
    ap.add_argument("--out", default="figures/figure1.png")
    args = ap.parse_args()

    out = PROJECT / args.out
    out.parent.mkdir(parents=True, exist_ok=True)
    a_png = out.with_name("figure1_A_sankey.png")
    b_png = out.with_name("figure1_B_maps.png")
    py = sys.executable

    # A: Sankey (its final height can grow slightly so all labels fit)
    subprocess.run([py, str(HERE / "plot_sankey.py"), "--width", str(args.sankey_width),
                    "--height", str(args.height), "--fontsize", str(args.fontsize),
                    "--order", args.order, "--left-layout", args.left_layout,
                    "--dpi", str(args.dpi), "-o", str(a_png)], check=True)
    sankey_h = Image.open(a_png).height / args.dpi

    # B: maps at the Sankey's height; width so four stacked maps fill that height
    maps_w = args.legend_width + sankey_h / 2.15
    subprocess.run([py, str(HERE / "plot_biome_maps.py"), "--layout", "column",
                    "--height", f"{sankey_h:.3f}", "--width", f"{maps_w:.3f}",
                    "--legend-width", str(args.legend_width), "--fontsize", str(args.fontsize),
                    "--dpi", str(args.dpi), "-o", str(b_png)], check=True)

    # Side by side, with the panel letters A and B
    a, b = Image.open(a_png).convert("RGB"), Image.open(b_png).convert("RGB")
    gap, top = int(args.gap * args.dpi), int(0.18 * args.dpi)
    h = max(a.height, b.height)
    fig = Image.new("RGB", (a.width + gap + b.width, h + top), "white")
    fig.paste(a, (0, top + (h - a.height) // 2))
    fig.paste(b, (a.width + gap, top + (h - b.height) // 2))
    bold = fm.findfont(fm.FontProperties(family=["Arial", "Liberation Sans", "DejaVu Sans"],
                                         weight="bold"))
    font = ImageFont.truetype(bold, int(10 / 72 * args.dpi))
    d = ImageDraw.Draw(fig)
    d.text((0, 0), "A", font=font, fill="black")
    d.text((a.width + gap, 0), "B", font=font, fill="black")
    fig.save(out, dpi=(args.dpi, args.dpi))
    return 0


if __name__ == "__main__":
    sys.exit(main())
