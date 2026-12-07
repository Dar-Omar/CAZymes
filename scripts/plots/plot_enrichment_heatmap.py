#!/usr/bin/env python3
"""
Heatmap of substrate-group enrichment per habitat category, and the tables
behind it, from biome_substrate_counts.tsv (made by plot_biome_substrate_stacked.py).

Enrichment of substrate group g in habitat h:
    (share of g's assignments found in h) / (share of all assignments found in h)
          = (count[h, g] / total of g) / (total of h / grand total)
Values above 1: g is over-represented in h relative to h's size; below 1: under-
represented. Colours show log2(enrichment), so 2-fold enrichment (+1) and 2-fold
depletion (-1) look equally strong; the colour scale is capped at +-CAP.
Cells show the enrichment ratio.

Rows are grouped by habitat type (in the order of Figure 1, from figure_colors.py;
thick white lines separate the types) and sorted by size within each type;
columns follow the order of the bar plot (largest substrate group first), or
are clustered with --cluster.

Inputs:  dbcan_1071/biome_substrate_counts.tsv
Outputs: figures/biome_substrate_enrichment_heatmap.png
         dbcan_1071/biome_substrate_enrichment.tsv       (enrichment ratios, habitat x group)
         dbcan_1071/biome_substrate_enrichment_long.tsv  (one row per habitat and group:
                                                          CAZymes, shares, enrichment, log2)
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

from figure_colors import PANELS

PROJECT = Path(__file__).resolve().parents[2]          # .../cazymes

CAP = 3.0        # colour scale limit in log2 units (3 = 8-fold)
HIDE_GROUPS = {"Other"}    # substrate groups left out of the heatmap and tables
DPI = 300

# Habitat category -> habitat type (rows are grouped by type)
CATEGORY_PANEL = {
    "Human digestive system": "Host-associated", "Mammal digestive system": "Host-associated",
    "Bird digestive system": "Host-associated", "Fish digestive system": "Host-associated",
    "Insect digestive system": "Host-associated", "Animal digestive system": "Host-associated",
    "Human other body sites": "Host-associated", "Plants": "Host-associated",
    "Other host-associated": "Host-associated",
    "Marine": "Aquatic", "Freshwater": "Aquatic", "Thermal springs": "Aquatic",
    "Non-marine saline & alkaline": "Aquatic", "Aquaculture": "Aquatic",
    "Engineered ecosystems": "Engineered", "Soil": "Terrestrial",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
})


def project_path(p):
    p = Path(p).expanduser()
    return p if p.is_absolute() else PROJECT / p


def text_color(rgb):
    r, g, b = rgb[:3]
    return "black" if 0.299 * r + 0.587 * g + 0.114 * b > 0.55 else "white"


def fmt_ratio(r):
    if r == 0:
        return "0"
    return f"{r:.1f}" if r >= 10 else f"{r:.2f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", default="dbcan_1071/biome_substrate_counts.tsv")
    ap.add_argument("--out", default="figures/biome_substrate_enrichment_heatmap.png")
    ap.add_argument("--table", default="dbcan_1071/biome_substrate_enrichment.tsv")
    ap.add_argument("--long", default="dbcan_1071/biome_substrate_enrichment_long.tsv")
    ap.add_argument("--cluster", action="store_true",
                    help="order substrate groups by hierarchical clustering of their profiles")
    ap.add_argument("--fontsize", type=float, default=8.0)
    args = ap.parse_args()

    counts = pd.read_csv(project_path(args.counts), sep="\t", index_col=0)
    counts = counts.drop(columns=[g for g in HIDE_GROUPS if g in counts.columns])

    # ---------------------------------------------------------------- enrichment
    total = counts.values.sum()
    group_tot = counts.sum(axis=0)                     # per substrate group
    hab_tot = counts.sum(axis=1)                       # per habitat
    group_share = counts.div(group_tot, axis=1)        # share of each group in each habitat
    hab_share = hab_tot / total                        # share of all assignments in each habitat
    enr = group_share.div(hab_share, axis=0)
    log2 = np.log2(enr.where(enr > 0))                 # 0 -> NaN (shown at the lower cap)

    # rows: by habitat type, then size; columns: bar-plot order (or clustered)
    unknown = [h for h in counts.index if h not in CATEGORY_PANEL]
    if unknown:
        print(f"WARNING: habitats without a type (shown last): {unknown}", file=sys.stderr)
    rank = {p: i for i, p in enumerate(PANELS)}
    rows = sorted(counts.index, key=lambda h: (rank.get(CATEGORY_PANEL.get(h), 99), -hab_tot[h]))
    cols = list(counts.columns)
    if args.cluster:
        try:
            from scipy.cluster.hierarchy import leaves_list, linkage
            prof = log2.clip(-CAP, CAP).fillna(-CAP).T.values
            cols = [cols[i] for i in leaves_list(linkage(prof, method="average"))]
        except ImportError:
            print("WARNING: scipy not installed; --cluster ignored", file=sys.stderr)

    enr, log2, counts = enr.loc[rows, cols], log2.loc[rows, cols], counts.loc[rows, cols]

    # ---------------------------------------------------------------- tables
    for path, table in ((args.table, enr.round(3)),):
        p = project_path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(p, sep="\t")
    long = pd.DataFrame({
        "Habitat": np.repeat(rows, len(cols)),
        "Substrate_group": cols * len(rows),
        "CAZymes": counts.values.ravel().astype(int),
        "Group_share_pct": (group_share.loc[rows, cols].values.ravel() * 100).round(3),
        "Habitat_share_pct": np.repeat((hab_share[rows].values * 100).round(3), len(cols)),
        "Enrichment": enr.values.ravel().round(3),
        "Log2_enrichment": log2.values.ravel().round(3),
    })
    long.to_csv(project_path(args.long), sep="\t", index=False)

    # ---------------------------------------------------------------- heatmap
    fs = args.fontsize
    nr, nc = len(rows), len(cols)
    cell = 0.42                                        # inches per cell
    fig_w, fig_h = nc * cell + 3.6, nr * cell + 2.6
    fig = plt.figure(figsize=(fig_w, fig_h))
    left, bottom = 2.6 / fig_w, 2.3 / fig_h
    ax = fig.add_axes([left, bottom, nc * cell / fig_w, nr * cell / fig_h])

    cmap = plt.get_cmap("RdBu_r")
    norm = TwoSlopeNorm(vmin=-CAP, vcenter=0, vmax=CAP)
    shown = log2.clip(-CAP, CAP).fillna(-CAP).values
    ax.imshow(shown, cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")

    for i in range(nr):
        for j in range(nc):
            rgb = cmap(norm(shown[i, j]))
            ax.text(j, i, fmt_ratio(enr.iat[i, j]), ha="center", va="center", fontsize=fs - 1.5,
                    color=text_color(rgb))

    # white grid between cells, thicker between habitat types
    for i in range(nr + 1):
        ax.axhline(i - 0.5, color="white", lw=0.6)
    for j in range(nc + 1):
        ax.axvline(j - 0.5, color="white", lw=0.6)
    types = [CATEGORY_PANEL.get(h) for h in rows]
    for i in range(1, nr):
        if types[i] != types[i - 1]:
            ax.axhline(i - 0.5, color="white", lw=3)

    ax.set_xticks(range(nc))
    ax.set_xticklabels(cols, rotation=45, ha="right", rotation_mode="anchor", fontsize=fs)
    ax.set_yticks(range(nr))
    ax.set_yticklabels(rows, fontsize=fs)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)

    # colour bar labelled as fold change
    cax = fig.add_axes([left + nc * cell / fig_w + 0.25 / fig_w, bottom + nr * cell / fig_h * 0.25,
                        0.15 / fig_w, nr * cell / fig_h * 0.5])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    ticks = np.arange(-CAP, CAP + 1)
    cb.set_ticks(ticks)
    cb.set_ticklabels([("≤" if t == -CAP else "≥" if t == CAP else "") +
                       (f"1/{2 ** -int(t)}" if t < 0 else f"{2 ** int(t)}") for t in ticks])
    cb.ax.tick_params(labelsize=fs - 0.5, length=2)
    cb.set_label("Enrichment (fold, log2 scale)", fontsize=fs)
    cb.outline.set_visible(False)


    out = project_path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=DPI, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()
