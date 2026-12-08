#!/usr/bin/env python3
"""
Heatmap of substrate-group enrichment per habitat category, and the tables
behind it, from biome_substrate_counts.tsv (made by plot_biome_substrate_stacked.py).

Each habitat is compared with all other habitats combined:
    enrichment of group g in habitat h
        = (share of g among h's assignments) / (share of g among all other habitats' assignments)
        = (n[h, g] / n[h]) / ((n[g] - n[h, g]) / (N - n[h]))
1 = same as elsewhere, 4 = four times more, 0.25 = four times less. Comparing
with the other habitats (not the whole dataset) avoids a ceiling for large
habitats, which would otherwise be compared partly with themselves.

Colours show log2(enrichment), capped at +-CAP (8-fold), so enrichment and
depletion of the same size look equally strong. Cells show the ratio where it
is at least LABEL_MIN_FOLD-fold up or down (set LABEL_MIN_FOLD = 1 to label every
cell); all values are in the tables. Substrate groups in HIDE_GROUPS are left out.

Rows follow ROW_ORDER, with thick white lines between habitat types; columns
follow the bar plot (largest substrate group first), or are clustered with --cluster.

Inputs:  dbcan_1071/biome_substrate_counts.tsv
Outputs: figures/biome_substrate_enrichment_heatmap.png
         dbcan_1071/biome_substrate_enrichment.tsv       (enrichment ratios, habitat x group)
         dbcan_1071/biome_substrate_enrichment_long.tsv  (one row per habitat and group:
                                                          CAZymes, % in habitat, % in other
                                                          habitats, enrichment, log2)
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
from matplotlib.patches import Rectangle

PROJECT = Path(__file__).resolve().parents[2]          # .../cazymes

CAP = 3.0                  # colour scale limit in log2 units (3 = 8-fold)
LABEL_MIN_FOLD = 2         # write the ratio in cells at least this many fold up or down
HIDE_GROUPS = {"Other"}    # substrate groups left out of the heatmap and tables
DPI = 300

# Row order (top to bottom); habitats not listed are added at the end
ROW_ORDER = [
    "Human digestive system", "Mammal digestive system", "Bird digestive system",
    "Animal digestive system", "Insect digestive system", "Fish digestive system",
    "Other host-associated", "Human other body sites", "Plants",
    "Marine", "Freshwater", "Thermal springs", "Non-marine saline & alkaline", "Aquaculture",
    "Engineered ecosystems", "Soil",
]

# Habitat type of each row (thick white lines are drawn where the type changes)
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

# Names shown on the figure (the tables keep the original names)
DISPLAY = {
    "Microbial EPS & OM polysaccharidases": "EPS and OM polysaccharidases",
    "Alpha-galactosidase": "Alpha-galactosidases",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7,
})


def project_path(p):
    p = Path(p).expanduser()
    return p if p.is_absolute() else PROJECT / p


def fold_label(t):
    """Colour-bar label for log2 value t, as a plain fold change."""
    edge = "≤" if t == -CAP else "≥" if t == CAP else ""
    return edge + (f"1/{2 ** -int(t)}" if t < 0 else f"{2 ** int(t)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", default="dbcan_1071/biome_substrate_counts.tsv")
    ap.add_argument("--out", default="figures/biome_substrate_enrichment_heatmap.png")
    ap.add_argument("--table", default="dbcan_1071/biome_substrate_enrichment.tsv")
    ap.add_argument("--long", default="dbcan_1071/biome_substrate_enrichment_long.tsv")
    ap.add_argument("--cluster", action="store_true",
                    help="order substrate groups by hierarchical clustering of their profiles")
    args = ap.parse_args()

    counts = pd.read_csv(project_path(args.counts), sep="\t", index_col=0)
    counts = counts.drop(columns=[g for g in HIDE_GROUPS if g in counts.columns])

    # ---------------------------------------------------------------- enrichment
    total = counts.values.sum()                         # all assignments
    group_tot = counts.sum(axis=0)                      # per substrate group
    hab_tot = counts.sum(axis=1)                        # per habitat
    in_hab = counts.div(hab_tot, axis=0)                # share of each group within each habitat
    rest = (group_tot - counts).div(total - hab_tot, axis=0)   # same, within all other habitats
    enr = in_hab / rest
    log2 = np.log2(enr.where(enr > 0))                  # 0 -> NaN (shown at the lower cap)

    # ---------------------------------------------------------------- order
    extra = [h for h in counts.index if h not in ROW_ORDER]
    if extra:
        print(f"WARNING: habitats not in ROW_ORDER (shown last): {extra}", file=sys.stderr)
    rows = [h for h in ROW_ORDER if h in counts.index] + extra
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
    table = project_path(args.table)
    table.parent.mkdir(parents=True, exist_ok=True)
    enr.round(3).to_csv(table, sep="\t")
    pd.DataFrame({
        "Habitat": np.repeat(rows, len(cols)),
        "Substrate_group": cols * len(rows),
        "CAZymes": counts.values.ravel().astype(int),
        "Pct_in_habitat": (in_hab.loc[rows, cols].values.ravel() * 100).round(3),
        "Pct_in_other_habitats": (rest.loc[rows, cols].values.ravel() * 100).round(3),
        "Enrichment": enr.values.ravel().round(3),
        "Log2_enrichment": log2.values.ravel().round(3),
    }).to_csv(project_path(args.long), sep="\t", index=False)

    # ---------------------------------------------------------------- heatmap
    nr, nc = len(rows), len(cols)
    cell = 0.25                                        # inches per cell
    lab_w, bot_h, right_w, top_h = 1.75, 1.5, 1.1, 0.1
    fig_w, fig_h = lab_w + nc * cell + right_w, bot_h + nr * cell + top_h
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([lab_w / fig_w, bot_h / fig_h, nc * cell / fig_w, nr * cell / fig_h])
    ax.set_xlim(0, nc)
    ax.set_ylim(nr, 0)

    cmap = plt.get_cmap("RdBu_r")
    norm = TwoSlopeNorm(vmin=-CAP, vcenter=0, vmax=CAP)
    for i in range(nr):
        for j in range(nc):
            v = log2.iat[i, j]
            v = -CAP if np.isnan(v) else min(max(v, -CAP), CAP)
            rgba = cmap(norm(v))
            ax.add_patch(Rectangle((j, i), 1, 1, facecolor=rgba, edgecolor="white", lw=0.6))
            r = enr.iat[i, j]
            if r == 0 or abs(np.log2(r)) >= np.log2(LABEL_MIN_FOLD):
                lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
                ax.text(j + 0.5, i + 0.5, f"{r:.1f}" if r >= 1 else f"{r:.2f}",
                        ha="center", va="center", fontsize=5.2,
                        color="white" if lum < 0.5 else "black")

    types = [CATEGORY_PANEL.get(h) for h in rows]
    for i in range(1, nr):
        if types[i] != types[i - 1]:
            ax.plot([0, nc], [i, i], color="white", lw=2.5)

    ax.set_xticks(np.arange(nc) + 0.5)
    ax.set_xticklabels([DISPLAY.get(c, c) for c in cols], rotation=45, ha="right",
                       rotation_mode="anchor")
    ax.set_yticks(np.arange(nr) + 0.5)
    ax.set_yticklabels(rows)
    ax.tick_params(length=0, pad=2)
    for sp in ax.spines.values():
        sp.set_visible(False)

    cax = fig.add_axes([(lab_w + nc * cell + 0.2) / fig_w, (bot_h + nr * cell * 0.25) / fig_h,
                        0.1 / fig_w, nr * cell * 0.5 / fig_h])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    ticks = np.arange(-CAP, CAP + 1)
    cb.set_ticks(ticks)
    cb.set_ticklabels([fold_label(t) for t in ticks])
    cb.ax.tick_params(labelsize=6, length=2, width=0.5)
    cb.outline.set_linewidth(0.4)
    cb.set_label("Enrichment relative to\nall other habitats (fold)", fontsize=6.5)

    out = project_path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=DPI, facecolor="white", bbox_inches="tight", pad_inches=0.04)


if __name__ == "__main__":
    main()
