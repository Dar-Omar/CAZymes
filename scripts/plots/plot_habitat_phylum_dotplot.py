#!/usr/bin/env python3
"""
Dot plots of substrate-group enrichment per phylum, one panel per habitat
category: rows = the seven main phyla (>1% of CAZymes classified to phylum level),
columns = substrate groups.

Within each habitat, each phylum is compared with all other CAZymes of that
habitat (all other phyla, and CAZymes without a phylum):
    enrichment of group g in phylum p, habitat h
        = (share of g among p's assignments in h) / (share of g among all other assignments in h)
1 = same as the rest of the habitat, 4 = four times more, 0.25 = four times less.

Each dot: colour = log2(enrichment) (capped at +-CAP, 8-fold);
          size   = the phylum's share (%) of the habitat's CAZymes in that substrate
                   group (dot area proportional to the share), i.e. how much of the
                   group the phylum contributes in that habitat.
Cells without CAZymes are left empty. Substrate groups are labelled once, under
the lowest panel of each column; every panel shares the same columns.

Counting: a CAZyme counts once for every (habitat, substrate group) pair it has,
under its phylum (from the taxonomy column, GTDB lineage from add_taxonomy.awk).

Inputs:  dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy.tsv
         (columns Substrate_group, Category, taxonomy)
Outputs: figures/habitat_phylum_substrate_dotplot.png
         dbcan_1071/habitat_phylum_substrate_enrichment.tsv  (one row per habitat, phylum
                                                              and group; see COLUMNS below)
"""
import argparse
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D

PROJECT = Path(__file__).resolve().parents[2]          # .../cazymes

# The seven phyla with >1% of CAZymes classified to phylum level, as named in the taxonomy column
PHYLA = ["Bacillota", "Bacteroidota", "Pseudomonadota", "Actinomycetota",
         "Verrucomicrobiota", "Bacillota I", "Planctomycetota"]
REST = "__rest__"                      # all other CAZymes (other phyla, no phylum)

CAP = 3.0                              # colour scale limit in log2 units (3 = 8-fold)
HIDE_GROUPS = {"Other"}                # substrate groups left out
EXCLUDE = {"Excluded", "UNMAPPED", "-", ""}
DPI = 300

PANEL_ORDER = [
    "Human digestive system", "Mammal digestive system", "Bird digestive system",
    "Animal digestive system", "Insect digestive system", "Fish digestive system",
    "Other host-associated", "Human other body sites", "Plants",
    "Marine", "Freshwater", "Thermal springs", "Non-marine saline & alkaline", "Aquaculture",
    "Engineered ecosystems", "Soil",
]
# Names shown on the figure (old group names are accepted too)
DISPLAY = {
    "Glycoconjugate-degrading enzymes": "Glycoconjugate-degrading",
    "Microbial EPS & OM polysaccharidases": "EPS and OM polysaccharidases",
    "Alpha-galactosidase": "Alpha-galactosidases",
}

# Dot size: area proportional to the phylum's share of the group (diameter DOT_MAX at 100%)
DOT_MAX, DOT_MIN = 6.6, 0.7            # points
SIZE_LEGEND = [5, 25, 50, 100]         # % shown in the size legend

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 6,
})


def project_path(p):
    p = Path(p).expanduser()
    return p if p.is_absolute() else PROJECT / p


def gtdb_name(name):
    """'Bacillota I' -> 'Bacillota_I' (GTDB spelling of split phyla)."""
    return re.sub(r" ([A-Z])$", r"_\1", name)


def dot_area(share_pct):
    """Marker area (pt^2): proportional to the share; small shares get a minimum visible size."""
    d = np.maximum(DOT_MAX * np.sqrt(np.asarray(share_pct, dtype=float) / 100), DOT_MIN)
    return d ** 2


def count(infile):
    """(habitat, phylum or REST, group) -> assignments, and distinct CAZymes per habitat."""
    combos, per_hab = None, None
    for ch in pd.read_csv(infile, sep="\t", usecols=["Substrate_group", "Category", "taxonomy"],
                          dtype=str, chunksize=1_000_000):
        ch = ch.dropna(subset=["Substrate_group", "Category"])
        ph = ch["taxonomy"].str.extract(r"p_([^;]+)", expand=False)
        ch["phylum"] = ph.where(ph.isin(PHYLA), REST)
        c = ch.groupby(["phylum", "Category", "Substrate_group"]).size()
        combos = c if combos is None else combos.add(c, fill_value=0)
        k = ch.groupby("Category").size()
        per_hab = k if per_hab is None else per_hab.add(k, fill_value=0)

    df = combos.rename("n").reset_index()
    df["habitat"] = df["Category"].str.split(";")
    df["group"] = df["Substrate_group"].str.split(";")
    df = df.explode("habitat").explode("group")
    df = df[~df["habitat"].isin(EXCLUDE) & ~df["group"].isin(EXCLUDE | HIDE_GROUPS)]
    long = df.groupby(["habitat", "phylum", "group"]).n.sum().reset_index()

    h = per_hab.rename("n").reset_index()
    h["habitat"] = h["Category"].str.split(";")
    hab_n = h.explode("habitat").groupby("habitat").n.sum()
    return long, hab_n


def enrichment(long, hab_n):
    """Per habitat: each phylum vs all other CAZymes of the habitat; plus the phylum's share of each group."""
    out = []
    for h, d in long.groupby("habitat"):
        t = d.pivot_table(index="phylum", columns="group", values="n", fill_value=0)
        g_tot = t.sum(axis=0)                          # all CAZymes of the habitat, per group
        total = t.values.sum()
        p_tot = t.sum(axis=1)
        t = t.drop(index=[REST], errors="ignore")
        p_tot = p_tot.drop(index=[REST], errors="ignore")
        in_p = t.div(p_tot, axis=0)
        rest = (g_tot - t).div(total - p_tot, axis=0)
        enr = in_p / rest
        share = t.div(g_tot, axis=1)
        out.append(pd.DataFrame({
            "Habitat": h,
            "Phylum": np.repeat(t.index, t.shape[1]),
            "Substrate_group": list(t.columns) * t.shape[0],
            "CAZymes": t.values.ravel().astype(int),
            "Pct_of_phylum": (in_p.values.ravel() * 100).round(3),
            "Pct_of_rest_of_habitat": (rest.values.ravel() * 100).round(3),
            "Enrichment": enr.values.ravel().round(3),
            "Phylum_share_of_group_pct": (share.values.ravel() * 100).round(3),
            "Habitat_CAZymes": int(hab_n.get(h, 0)),
        }))
    res = pd.concat(out, ignore_index=True)
    res["Log2_enrichment"] = np.log2(res["Enrichment"].where(res["Enrichment"] > 0)).round(3)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="infile",
                    default="dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy.tsv")
    ap.add_argument("--table", default="dbcan_1071/habitat_phylum_substrate_enrichment.tsv")
    ap.add_argument("--out", default="figures/habitat_phylum_substrate_dotplot.png")
    ap.add_argument("--replot", action="store_true", help="redraw from --table without recounting")
    args = ap.parse_args()
    table = project_path(args.table)

    # ---------------------------------------------------------------- data
    if args.replot:
        res = pd.read_csv(table, sep="\t")
    else:
        long, hab_n = count(project_path(args.infile))
        res = enrichment(long, hab_n)
        table.parent.mkdir(parents=True, exist_ok=True)
        res.to_csv(table, sep="\t", index=False)

    habitats = [h for h in PANEL_ORDER if h in set(res["Habitat"])]
    habitats += sorted(set(res["Habitat"]) - set(habitats))
    phyla = [p for p in PHYLA if p in set(res["Phylum"])]
    missing = [p for p in PHYLA if p not in phyla]
    if missing:
        print(f"WARNING: phyla not found in the taxonomy column: {missing}", file=sys.stderr)
    order = res.groupby("Substrate_group")["CAZymes"].sum().sort_values(ascending=False)
    cols = list(order.index)                                  # largest group first, as in the bar plot
    nr, nc = len(phyla), len(cols)
    ri, ci = {p: i for i, p in enumerate(phyla)}, {g: j for j, g in enumerate(cols)}

    # ---------------------------------------------------------------- layout (inches)
    ncol_p = 4
    nrow_p = math.ceil(len(habitats) / ncol_p)
    cell = 0.095
    pw, ph = nc * cell, nr * cell
    lab_w, gap_x, title_h, gap_y, bot_lab_h, leg_h = 0.85, 0.1, 0.15, 0.1, 1.45, 0.75
    row_h = title_h + ph + gap_y
    fig_w = lab_w + ncol_p * pw + (ncol_p - 1) * gap_x + 0.05
    fig_h = 0.05 + nrow_p * row_h + bot_lab_h + leg_h
    fig = plt.figure(figsize=(fig_w, fig_h))
    tops = [fig_h - 0.05 - r * row_h for r in range(nrow_p)]
    last_row = {}                                    # lowest panel in each column gets the labels
    for k in range(len(habitats)):
        last_row[k % ncol_p] = k // ncol_p

    cmap = plt.get_cmap("RdBu_r")
    norm = TwoSlopeNorm(vmin=-CAP, vcenter=0, vmax=CAP)

    for k, h in enumerate(habitats):
        r, c = divmod(k, ncol_p)
        x0 = lab_w + c * (pw + gap_x)
        y0 = tops[r] - title_h - ph
        ax = fig.add_axes([x0 / fig_w, y0 / fig_h, pw / fig_w, ph / fig_h])
        d = res[(res["Habitat"] == h) & (res["CAZymes"] > 0) & res["Phylum"].isin(phyla)]
        v = d["Log2_enrichment"].fillna(-CAP).clip(-CAP, CAP)
        ax.scatter([ci[g] + 0.5 for g in d["Substrate_group"]], [ri[p] + 0.5 for p in d["Phylum"]],
                   s=dot_area(d["Phylum_share_of_group_pct"].values), c=cmap(norm(v.values)),
                   edgecolors="0.55", linewidths=0.2, zorder=3)
        ax.set_xlim(0, nc)
        ax.set_ylim(nr, 0)
        ax.set_xticks(np.arange(nc) + 0.5)
        ax.set_yticks(np.arange(nr) + 0.5)
        ax.grid(color="0.93", lw=0.4, zorder=0)
        ax.tick_params(length=0, pad=1.5)
        ax.set_yticklabels([gtdb_name(p) for p in phyla] if c == 0 else [])
        if r == last_row[c]:                         # column labels once, under the lowest panel
            ax.set_xticklabels([DISPLAY.get(g, g) for g in cols], rotation=90, ha="center", va="top")
        else:
            ax.set_xticklabels([])
        for sp in ax.spines.values():
            sp.set_linewidth(0.4)
            sp.set_color("0.6")
        ax.text(0, 1 + 0.03 / ph, h, transform=ax.transAxes,
                ha="left", va="bottom", fontsize=6, fontweight="bold")

    # ---------------------------------------------------------------- legends (below the panels)
    ly = tops[-1] - title_h - ph - bot_lab_h - 0.05
    cax = fig.add_axes([lab_w / fig_w, (ly - 0.09) / fig_h, 1.6 / fig_w, 0.09 / fig_h])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    ticks = np.arange(-CAP, CAP + 1)
    cb.set_ticks(ticks)
    cb.set_ticklabels([("≤" if t == -CAP else "≥" if t == CAP else "") +
                       (f"1/{2 ** -int(t)}" if t < 0 else f"{2 ** int(t)}") for t in ticks])
    cb.ax.tick_params(labelsize=5.5, length=2, width=0.4)
    cb.outline.set_linewidth(0.4)
    cb.ax.xaxis.set_label_position("top")
    cb.set_label("Enrichment relative to the rest of the habitat (fold)", fontsize=6, labelpad=3)

    handles = [Line2D([], [], marker="o", linestyle="", markersize=math.sqrt(dot_area(s)),
                      markerfacecolor="0.6", markeredgecolor="0.4", markeredgewidth=0.2)
               for s in SIZE_LEGEND]
    fig.legend(handles, [f"{s}%" for s in SIZE_LEGEND],
               title="Phylum's share of the substrate group in the habitat",
               ncol=len(SIZE_LEGEND), loc="upper left",
               bbox_to_anchor=((lab_w + 2.2) / fig_w, (ly + 0.12) / fig_h),
               frameon=False, fontsize=5.5, title_fontsize=6, columnspacing=1.2,
               handletextpad=0.3, alignment="left")

    out = project_path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=DPI, facecolor="white", bbox_inches="tight", pad_inches=0.04)


if __name__ == "__main__":
    main()
