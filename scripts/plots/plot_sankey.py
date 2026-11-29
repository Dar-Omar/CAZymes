#!/usr/bin/env python3
"""
Compact two-column Sankey diagram (Figure 1A): panel (left) -> habitat
category (right), band heights proportional to the number of distinct CAZymes.

Colours and order come from figure_colors.py, shared with plot_biome_maps.py:
left nodes use the panel colours, right nodes and bands the category colours.

Layout: nodes are packed tightly (small fixed gaps), so the large flows fill the
figure. Small right-hand nodes get just enough room for their label. Flows
thinner than --min-band are widened to it so they stay visible. Left-hand
labels show the distinct CAZymes per panel (panel_totals.tsv), which can be
smaller than the sum of its flows (a CAZyme in several categories feeds each).

Inputs (from make_sankey_tsv.py):
    dbcan_1071/sankey.tsv        panel, category, cazymes
    dbcan_1071/panel_totals.tsv  panel, cazymes
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch, Rectangle

from figure_colors import CATEGORY_COLORS, PANEL_COLORS, PANELS

PROJECT = Path(__file__).resolve().parents[2]          # .../cazymes

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
})


def project_path(p):
    p = Path(p).expanduser()
    return p if p.is_absolute() else PROJECT / p


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tsv", nargs="?", default="dbcan_1071/sankey.tsv")
    p.add_argument("--totals", default="dbcan_1071/panel_totals.tsv",
                   help="TSV (panel, cazymes) for the left labels; if missing, labels show the sum of flows")
    p.add_argument("-o", "--out", nargs="+", default=["figures/figure1_A_sankey.png"])
    p.add_argument("--scale", choices=["linear", "sqrt", "log"], default="linear",
                   help="how band heights scale with CAZyme counts (labels always show true counts)")
    p.add_argument("--order", choices=["grouped", "size"], default="size",
                   help="right-hand nodes sorted by size across all panels (bands cross between "
                        "panels), or grouped by panel (fewer crossings)")
    p.add_argument("--width", type=float, default=3.0, help="figure width (inches)")
    p.add_argument("--height", type=float, default=7.0,
                   help="figure height (inches); raised automatically if the labels need more room")
    p.add_argument("--fontsize", type=float, default=7.0)
    p.add_argument("--gap", type=float, default=1.5, help="gap between right-hand nodes (points)")
    p.add_argument("--left-layout", choices=["packed", "spread"], default="spread",
                   help="left nodes spread over the full height, or packed together and centred")
    p.add_argument("--left-gap", type=float, default=12.0, help="gap between left-hand nodes (points)")
    p.add_argument("--node-width", type=float, default=7.0, help="node width (points)")
    p.add_argument("--min-band", type=float, default=2.0,
                   help="thinnest band drawn (points); small flows are widened to this")
    p.add_argument("--alpha", type=float, default=0.7, help="band opacity")
    p.add_argument("--dpi", type=int, default=300)
    return p.parse_args()


def draw_band(ax, x0, x1, y0_top, y0_bot, y1_top, y1_bot, color, alpha):
    """Filled S-shaped ribbon between two vertical segments (cubic Bezier edges)."""
    xm = (x0 + x1) / 2
    verts = [(x0, y0_top), (xm, y0_top), (xm, y1_top), (x1, y1_top),
             (x1, y1_bot), (xm, y1_bot), (xm, y0_bot), (x0, y0_bot), (x0, y0_top)]
    codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4,
             MPath.LINETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MPath(verts, codes), facecolor=color, edgecolor="none",
                           alpha=alpha, lw=0, zorder=1))


def spread(targets, sep, lo, hi):
    """Place labels (sorted top->bottom) at least `sep` apart, each as close to its node as possible."""
    n = len(targets)
    if n == 0:
        return []
    blocks = [[i, i] for i in range(n)]

    def top(b):
        k = b[1] - b[0] + 1
        t = np.mean(targets[b[0]:b[1] + 1]) - (k - 1) * sep / 2
        return min(max(t, lo), max(lo, hi - (k - 1) * sep))

    merged = True
    while merged:
        merged = False
        for j in range(len(blocks) - 1):
            a, b = blocks[j], blocks[j + 1]
            if top(b) < top(a) + (a[1] - a[0] + 1) * sep:
                blocks[j] = [a[0], b[1]]
                del blocks[j + 1]
                merged = True
                break
    ys = []
    for b in blocks:
        t = top(b)
        ys.extend(t + k * sep for k in range(b[1] - b[0] + 1))
    return ys


def load_left_totals(path, df, panels):
    """Distinct CAZymes per panel from `path`; falls back to the sum of flows."""
    flow_sums = df.groupby("panel")["cazymes"].sum()
    if not path.exists():
        print(f"warning: {path} not found; left labels show the sum of flows", file=sys.stderr)
        return flow_sums
    t = pd.read_csv(path, sep="\t").set_index("panel")["cazymes"]
    return t.reindex(panels).fillna(flow_sums)


def slots(values, s, gap, line, min_band):
    """Height of each right-hand node and the vertical slot it occupies (points)."""
    h = np.maximum(values * s, min_band)
    return h, np.maximum(h + gap, line)


def main():
    a = parse_args()

    # ------------------------------------------------------------------ data
    df = pd.read_csv(project_path(a.tsv), sep="\t")
    df = df[df["panel"].isin(PANELS)].copy()
    df["cazymes"] = df["cazymes"].astype(float)
    df["v"] = {"linear": df["cazymes"],
               "sqrt": np.sqrt(df["cazymes"]),
               "log": np.log10(df["cazymes"] + 1)}[a.scale]
    df["panel_rank"] = df["panel"].map(PANELS.index)
    if a.order == "grouped":
        df = df.sort_values(["panel_rank", "cazymes"], ascending=[True, False])
    else:
        df = df.sort_values("cazymes", ascending=False)
    df = df.reset_index(drop=True)
    panels = [p for p in PANELS if p in set(df["panel"])]
    colour = {c: CATEGORY_COLORS.get(c, PANEL_COLORS[p]) for c, p in zip(df["category"], df["panel"])}

    # ------------------------------------------------------------------ layout (units: points, y down)
    line = a.fontsize * 1.25
    margin = 6.0
    vals = df["v"].to_numpy()

    H = a.height * 72 - 2 * margin
    lo_s, hi_s = 0.0, H / vals.sum()
    if slots(vals, 0.0, a.gap, line, a.min_band)[1].sum() > H * 0.8:
        H = slots(vals, 0.0, a.gap, line, a.min_band)[1].sum() / 0.8
        hi_s = H / vals.sum()
        print(f"note: height raised to {(H + 2 * margin) / 72:.1f} in so all labels fit", file=sys.stderr)
    for _ in range(100):
        mid = (lo_s + hi_s) / 2
        if slots(vals, mid, a.gap, line, a.min_band)[1].sum() > H:
            hi_s = mid
        else:
            lo_s = mid
    h, slot = slots(vals, lo_s, a.gap, line, a.min_band)
    df["h"] = h

    # Right column: each node centred in its slot
    y = margin
    r_top = []
    for hh, sl in zip(h, slot):
        r_top.append(y + (sl - a.gap - hh) / 2 if sl > hh + a.gap else y)
        y += sl
    df["r_top"] = r_top
    df["r_bot"] = df["r_top"] + df["h"]
    right_end = df["r_bot"].max()

    # Left column: node height = sum of its bands
    left_h = {p: df.loc[df["panel"] == p, "h"].sum() for p in panels}
    S = sum(left_h.values())
    span = right_end - margin
    gap_l = (max(a.left_gap, (span - S) / (len(panels) - 1))
             if a.left_layout == "spread" and len(panels) > 1 else a.left_gap)
    y = margin + max(0.0, (span - S - gap_l * (len(panels) - 1)) / 2)
    left = {}
    for p in panels:
        left[p] = (y, y + left_h[p])
        y += left_h[p] + gap_l

    # Each panel's bands leave in the order of their targets (fewer crossings)
    cursor = {p: left[p][0] for p in panels}
    df["l_top"] = 0.0
    df["l_bot"] = 0.0
    for i in df.sort_values("r_top").index:
        p = df.at[i, "panel"]
        df.at[i, "l_top"] = cursor[p]
        cursor[p] += df.at[i, "h"]
        df.at[i, "l_bot"] = cursor[p]

    # ------------------------------------------------------------------ figure
    W = a.width * 72
    fig_h = (max(right_end, y - gap_l) + margin) / 72
    fig = plt.figure(figsize=(a.width, fig_h))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(fig_h * 72, 0)
    ax.axis("off")

    nw = a.node_width
    xl0 = 0.22 * W                  # room for left labels
    xl1 = xl0 + nw
    xr1 = 0.60 * W                  # right labels start after this
    xr0 = xr1 - nw

    for _, r in df.iterrows():
        draw_band(ax, xl1, xr0, r.l_top, r.l_bot, r.r_top, r.r_bot, colour[r.category], a.alpha)
    for p in panels:
        t, b = left[p]
        ax.add_patch(Rectangle((xl0, t), nw, b - t, facecolor=PANEL_COLORS[p], edgecolor="none", zorder=2))
    for _, r in df.iterrows():
        ax.add_patch(Rectangle((xr0, r.r_top), nw, r.h, facecolor=colour[r.category],
                               edgecolor="none", zorder=2))

    # Right labels: category + distinct CAZymes, beside their node
    for _, r in df.iterrows():
        ax.text(xr1 + 4, (r.r_top + r.r_bot) / 2, f"{r.category}  {int(r.cazymes):,}",
                ha="left", va="center", fontsize=a.fontsize, zorder=3)

    # Left labels: panel + distinct CAZymes
    totals = load_left_totals(project_path(a.totals), df, panels)
    centres = [(left[p][0] + left[p][1]) / 2 for p in panels]
    lab_y = spread(centres, 2.4 * line, margin, fig_h * 72 - margin)
    for p, yc, yl in zip(panels, centres, lab_y):
        ax.text(xl0 - 5, yl, f"{p}\n{int(totals[p]):,}", ha="right", va="center",
                fontsize=a.fontsize + 0.5, fontweight="bold", linespacing=1.15, zorder=3)
        if abs(yl - yc) > 0.5:
            ax.plot([xl0 - 1, xl0 - 4], [yc, yl], color="0.55", lw=0.4)

    for out in a.out:
        path = project_path(out)
        path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(path, dpi=a.dpi, bbox_inches="tight", pad_inches=0.05, facecolor="white")


if __name__ == "__main__":
    main()
