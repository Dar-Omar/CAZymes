#!/usr/bin/env python3
"""
World maps of CAZyme sampling locations from map_points_biome.tsv: one map per
panel (Host-associated, Aquatic, Engineered, Terrestrial), dots coloured by
habitat category and sized by the number of distinct CAZymes at that location.

Order, panel colours and category colours come from figure_colors.py, shared
with plot_sankey.py (Figure 1A), so both panels use the same colours.

Each panel has its own three size-legend numbers (the highest power of ten at
or below the panel's largest dot, and the two powers below it), but the three
legend dot sizes are the same in every panel. Dot sizes are therefore
comparable within a panel, not between panels.

Layouts
  grid    2 x 2 maps, size legend above and category legend below each map (default)
  column  4 maps stacked, legends to the right

Cartopy downloads coastline data on first use (needs internet once).
"""

import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_hex, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from figure_colors import CATEGORY_COLORS, OTHER, PANEL_COLORS, PANELS, WRAP

PROJECT = Path(__file__).resolve().parents[2]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})


def project_path(p):
    """Relative paths are taken from the project directory."""
    p = Path(p).expanduser()
    return p if p.is_absolute() else PROJECT / p


def shades(base, n):
    """n colours from one base colour, for categories without a fixed colour."""
    rgb = np.array(to_rgb(base))
    steps = [0, -0.35, 0.4, 0.7, -0.6, 0.85]
    steps = (steps * (n // len(steps) + 1))[:n]
    return [to_hex(np.clip(rgb + (1 - rgb) * f if f > 0 else rgb * (1 + f), 0, 1)) for f in steps]


def legend_values(values):
    t = max(2, math.floor(math.log10(values.max()) + 1e-9))
    return [10 ** (t - 2), 10 ** (t - 1), 10 ** t]


def size_scale(vals, sizes, sfloor):
    """The panel's three legend numbers -> the three shared dot areas,
    log scale in between, end segments extended beyond."""
    xs = np.log10(np.asarray(vals, dtype=float))
    s1, s2, s3 = sizes

    def size(n):
        x = np.log10(np.asarray(n, dtype=float))
        lo = s1 + (s2 - s1) * (x - xs[0]) / (xs[1] - xs[0])
        hi = s2 + (s3 - s2) * (x - xs[1]) / (xs[2] - xs[1])
        return np.maximum(np.where(x <= xs[1], lo, hi), sfloor)

    return size


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--points", default="dbcan_1071/map_points_biome.tsv")
    ap.add_argument("-o", "--out", nargs="+",
                    default=["figures/biome_maps.pdf", "figures/biome_maps.png"])
    ap.add_argument("--layout", choices=["grid", "column"], default="grid")
    ap.add_argument("--width", type=float, default=7.2, help="final width (inches)")
    ap.add_argument("--height", type=float, default=5.6, help="final height (inches)")
    ap.add_argument("--fontsize", type=float, default=7.0)
    ap.add_argument("--legend-width", type=float, default=1.6,
                    help="column layout: inches kept to the right of the maps for legends")
    ap.add_argument("--sizes", default="4,25,90",
                    help="dot areas (pt^2) for the 3 legend numbers, same in every panel")
    ap.add_argument("--sfloor", type=float, default=1.5, help="smallest dot area (pt^2)")
    ap.add_argument("--legend", action="append", default=[],
                    help="three size-legend numbers for a panel, e.g. "
                         "'Aquatic=1000,10000,100000' (repeatable)")
    ap.add_argument("--dpi", type=int, default=300)
    args = ap.parse_args()

    fs = args.fontsize
    sizes = [float(v) for v in args.sizes.split(",")]
    fixed = {}
    for item in args.legend:
        panel, vals = item.split("=", 1)
        nums = sorted(int(v) for v in vals.split(","))
        if len(nums) != 3:
            raise SystemExit(f"--legend needs exactly 3 numbers: {item}")
        fixed[panel.strip()] = nums

    df = pd.read_csv(project_path(args.points), sep="\t")
    panels = [p for p in PANELS if p in set(df["panel"])]

    if args.layout == "column":
        fig, axes = plt.subplots(len(panels), 1, figsize=(args.width, args.height),
                                 subplot_kw={"projection": ccrs.Robinson()})
        fig.subplots_adjust(left=0.0, right=1 - args.legend_width / args.width,
                            top=0.99, bottom=0.01, hspace=0.06)
    else:
        nrows = math.ceil(len(panels) / 2)
        fig, axes = plt.subplots(nrows, 2, figsize=(args.width, args.height),
                                 subplot_kw={"projection": ccrs.Robinson()})
        fig.subplots_adjust(left=0.0, right=1.0, top=0.93, bottom=0.10,
                            wspace=0.04, hspace=0.55)
    axes = np.atleast_1d(axes).ravel()
    legends = []

    for ax, panel in zip(axes, panels):
        ax.set_global()
        ax.add_feature(cfeature.LAND, facecolor="#e3e3e3", edgecolor="none")
        ax.spines["geo"].set_visible(False)
        ax.text(0.01, 0.03, panel, transform=ax.transAxes, fontsize=fs, fontweight="bold")

        # largest dots first, so smaller ones are drawn on top and stay visible
        d = df[df["panel"] == panel].sort_values("cazymes", ascending=False)
        cats = (d[["category", "category_rank"]].drop_duplicates()
                .sort_values("category_rank")["category"].tolist())
        missing = [c for c in cats if c != "Other" and c not in CATEGORY_COLORS]
        colour = dict(zip(missing, shades(PANEL_COLORS[panel], len(missing))))
        colour.update({c: CATEGORY_COLORS[c] for c in cats if c in CATEGORY_COLORS})
        colour["Other"] = OTHER

        vals = fixed.get(panel) or legend_values(d["cazymes"])
        size = size_scale(vals, sizes, args.sfloor)

        ax.scatter(d["lon"], d["lat"], s=size(d["cazymes"]),
                   c=d["category"].map(colour), edgecolors="black", linewidths=0.25,
                   alpha=0.9, transform=ccrs.PlateCarree(), zorder=3)

        cat_handles = [Patch(facecolor=colour[c], edgecolor="black", linewidth=0.4) for c in cats]
        size_handles = [Line2D([], [], marker="o", linestyle="",
                               markersize=math.sqrt(float(size(v))),
                               markerfacecolor="black", markeredgecolor="black")
                        for v in vals]
        size_labels = [f"{v:,}" for v in vals]

        if args.layout == "column":
            size_leg = ax.legend(size_handles, size_labels, title="CAZymes",
                                 title_fontsize=fs - 0.5, fontsize=fs - 0.5,
                                 loc="upper left", bbox_to_anchor=(1.03, 1.0),
                                 frameon=False, labelspacing=0.35, borderaxespad=0,
                                 handletextpad=0.5, alignment="left")
            ax.add_artist(size_leg)
            # category legend directly under the size legend
            fig.canvas.draw()
            bb = size_leg.get_window_extent(fig.canvas.get_renderer()) \
                         .transformed(ax.transAxes.inverted())
            cat_leg = ax.legend(cat_handles, [WRAP.get(c, c) for c in cats],
                                fontsize=fs - 0.5, loc="upper left",
                                bbox_to_anchor=(1.03, bb.y0 - 0.06), frameon=False,
                                handlelength=1.0, handleheight=0.8, labelspacing=0.25,
                                borderaxespad=0)
        else:
            size_leg = ax.legend(size_handles, size_labels, title="CAZymes",
                                 title_fontsize=fs - 0.5, fontsize=fs - 0.5,
                                 loc="lower center", bbox_to_anchor=(0.5, 0.98),
                                 ncol=3, frameon=False, columnspacing=1.2,
                                 handletextpad=0.4)
            ax.add_artist(size_leg)
            cat_leg = ax.legend(cat_handles, cats, fontsize=fs - 0.5,
                                loc="upper center", bbox_to_anchor=(0.5, -0.01),
                                ncol=3, frameon=False, handlelength=1.0,
                                columnspacing=1.0)
        legends += [size_leg, cat_leg]

    for ax in axes[len(panels):]:
        ax.set_visible(False)

    for out in args.out:
        path = project_path(out)
        path.parent.mkdir(parents=True, exist_ok=True)
        if args.layout == "column":
            fig.savefig(path, dpi=args.dpi)
        else:
            fig.savefig(path, dpi=args.dpi, bbox_inches="tight", pad_inches=0.05,
                        bbox_extra_artists=legends)


if __name__ == "__main__":
    main()
