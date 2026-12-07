#!/usr/bin/env python3
"""
Overlapping bars: one bar per habitat category; every substrate group is drawn
from 0 to its own count, tallest at the back and shortest in front, so each
colour ends at its real value on the y-axis. Categories with similar values
share a panel.

Every substrate group (count > 0) is labelled with the share (%) of that group
that falls in this category (e.g. 200 Pectinases in total, 10 in Plants -> "5").
The label goes inside its colour's visible part when it fits; where that part
is too thin, it goes beside the bar in a box of the same colour, joined by a
thin line. No label is left out.

Counting: each CAZyme counts once for every (category, substrate group) pair it
has. "n" under each category name is the number of distinct CAZymes in it.
Panels: categories are sorted by their tallest substrate group; a new panel
starts when the tallest bar in the current panel would be more than MAX_RATIO
times the next category's, so bars in a panel share one y-axis.

Inputs:  dbcan_1071/overview_2_substrates_group_biomes_category.tsv
         (columns Substrate_group and Category, both ";"-separated)
Outputs: figures/biome_substrate_overlap.png
         dbcan_1071/biome_substrate_counts.tsv     (counts per category and group)
         dbcan_1071/biome_substrate_share_pct.tsv  (% of each group in each category)
"""
import argparse
import sys
from pathlib import Path

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.ticker import FuncFormatter

PROJECT = Path(__file__).resolve().parents[2]          # .../cazymes

EXCLUDE = {"Excluded", "UNMAPPED", "-", ""}
HIDE_GROUPS = {"Other"}    # substrate groups left out of the figure and tables
MAX_RATIO = 3          # larger -> fewer panels; smaller -> more panels
PERCENT = False        # True: % of the category's substrate assignments instead of counts

FIG_HEIGHT = 16.0      # inches; taller -> more labels fit inside
WIDTH_PER_BIOME = 1.8  # inches per category slot (bar + room for outside labels)
BAR_W = 0.55           # bar width (category spacing is 1)
LABEL_SIZE = 6.5       # font size of the percentage labels
DPI = 300

SUBSTRATE_COLORS = {   # one distinct colour per substrate group
    "Glycoconjugate-degrading enzymes":     "#0067A5",
    "Peptidoglycanases":                    "#008856",
    "Alpha-glucanases":                     "#F38400",
    "Pectinases":                           "#BE0032",
    "Xylanases/xyloglucanases":             "#F3C300",
    "Arabinogalactanases":                  "#882D17",
    "Chitinases":                           "#875692",
    "Beta-glucanases":                      "#A1CAF1",
    "Microbial EPS & OM polysaccharidases": "#8DB600",
    "Fructanases":                          "#DCD300",
    "Alpha-galactosidase":                  "#E68FAC",
    "Mannanases":                           "#00B5B8",
    "Di-/trisaccharidases":                 "#2B3D26",
    "Ligninases":                           "#654522",
    "Cellulases":                           "#F99379",
    "Algal polysaccharidases":              "#C2B280",
    "Other":                                "#848482",
}


def project_path(p):
    p = Path(p).expanduser()
    return p if p.is_absolute() else PROJECT / p


def text_color(c):
    """Black text on light colours, white on dark ones."""
    r, g, b = to_rgb(c)
    return "black" if 0.299 * r + 0.587 * g + 0.114 * b > 0.6 else "white"


def fmt_pct(p):
    return f"{p:.0f}" if p >= 10 else (f"{p:.1f}" if p >= 0.1 else f"{p:.2f}")


def spread(ys, gap, lo, hi):
    """Move label heights apart by at least `gap`, staying within [lo, hi] and close to the originals."""
    order = sorted(range(len(ys)), key=lambda k: ys[k])
    pos = [ys[k] for k in order]
    for j in range(len(pos)):
        pos[j] = max(pos[j], lo if j == 0 else pos[j - 1] + gap)
    if pos and pos[-1] > hi:
        pos[-1] = hi
        for j in range(len(pos) - 2, -1, -1):
            pos[j] = min(pos[j], pos[j + 1] - gap)
    crowded = bool(pos) and pos[0] < lo - 1e-9
    out = [0.0] * len(ys)
    for j, k in enumerate(order):
        out[k] = pos[j]
    return out, crowded


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="infile",
                    default="dbcan_1071/overview_2_substrates_group_biomes_category.tsv")
    ap.add_argument("--out", default="figures/biome_substrate_overlap.png")
    ap.add_argument("--counts", default="dbcan_1071/biome_substrate_counts.tsv")
    ap.add_argument("--shares", default="dbcan_1071/biome_substrate_share_pct.tsv")
    args = ap.parse_args()
    infile, out = project_path(args.infile), project_path(args.out)

    # 1. count (category, substrate group) pairs and distinct CAZymes per category;
    #    identical value combinations are compressed first, so 10M rows stay fast
    combos, cats = None, None
    for ch in pd.read_csv(infile, sep="\t", usecols=["Substrate_group", "Category"], dtype=str,
                          chunksize=1_000_000):
        ch = ch.dropna()
        c = ch.groupby(["Category", "Substrate_group"]).size()
        combos = c if combos is None else combos.add(c, fill_value=0)
        k = ch.groupby("Category").size()
        cats = k if cats is None else cats.add(k, fill_value=0)

    df = combos.rename("n").reset_index()
    df["biome"] = df["Category"].str.split(";")
    df["substrate"] = df["Substrate_group"].str.split(";")
    df = df.explode("biome").explode("substrate")
    df = df[~df["biome"].isin(EXCLUDE) & ~df["substrate"].isin(EXCLUDE)]
    tab = df.groupby(["biome", "substrate"]).n.sum().unstack(fill_value=0)
    tab = tab.drop(columns=[g for g in HIDE_GROUPS if g in tab.columns])

    # distinct CAZymes per category (n under the names)
    cz = cats.rename("n").reset_index()
    cz["biome"] = cz["Category"].str.split(";")
    total = cz.explode("biome").groupby("biome").n.sum().reindex(tab.index)

    subs = [s for s in SUBSTRATE_COLORS if s in tab.columns]
    extra = [s for s in tab.columns if s not in SUBSTRATE_COLORS]
    if extra:
        print("WARNING: substrate groups without a colour (shown grey):", extra, file=sys.stderr)
    tab = tab[subs + extra]
    for path, table in ((args.counts, tab),
                        (args.shares, (tab.div(tab.sum(axis=0), axis=1) * 100).round(2))):
        p = project_path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(p, sep="\t")

    # share of each substrate group that falls in each category (each column sums to 100)
    share = tab.div(tab.sum(axis=0), axis=1) * 100
    vals = tab.div(tab.sum(axis=1), axis=0) * 100 if PERCENT else tab
    top = vals.max(axis=1).sort_values(ascending=False)   # height of each category's tallest bar

    # 2. group categories with similar heights into panels
    panels, cur = [], []
    for b, n in top.items():
        if cur and top[cur[0]] / max(n, 1e-9) > MAX_RATIO:
            panels.append(cur)
            cur = []
        cur.append(b)
    panels.append(cur)

    # 3. plot (layout fixed first, so label sizes can be converted to data units)
    fig_width = WIDTH_PER_BIOME * len(top) + 4
    fig, axes = plt.subplots(1, len(panels), figsize=(fig_width, FIG_HEIGHT),
                             gridspec_kw={"width_ratios": [len(p) + 0.1 for p in panels], "wspace": 0.25})
    axes = [axes] if len(panels) == 1 else axes
    fig.subplots_adjust(left=0.05, right=0.88, bottom=0.14, top=0.97)

    label_h_pts = LABEL_SIZE * 1.6                    # height one label needs, in points
    crowded_bars = []

    for ax, biomes in zip(axes, panels):
        ymax = top[biomes].max() * 1.03
        x_lo, x_hi = -0.55, len(biomes) - 0.45
        pos = ax.get_position()
        axis_h_pts = pos.height * FIG_HEIGHT * 72
        axis_w_pts = pos.width * fig_width * 72
        gap = label_h_pts / axis_h_pts * ymax         # label height in data units
        bar_w_pts = BAR_W * axis_w_pts / (x_hi - x_lo)

        for i, b in enumerate(biomes):
            bar_x = i - 0.15                          # bar centre; slot's right part holds outside labels
            right = bar_x + BAR_W / 2
            v = vals.loc[b].sort_values(ascending=False)   # tallest first = drawn at the back
            items = [(s, y) for s, y in v.items() if y > 0]
            for z, (sub, y) in enumerate(items):
                ax.bar(bar_x, y, width=BAR_W, color=SUBSTRATE_COLORS.get(sub, "#bbbbbb"),
                       edgecolor="white", linewidth=0.4, zorder=2 + z)

            outside = []                              # (substrate, y of visible part's middle, text)
            for k, (sub, y) in enumerate(items):
                lower = items[k + 1][1] if k + 1 < len(items) else 0
                txt = fmt_pct(share.at[b, sub])
                txt_w_pts = LABEL_SIZE * 0.62 * len(txt) + 4
                col = SUBSTRATE_COLORS.get(sub, "#bbbbbb")
                if (y - lower) >= gap and txt_w_pts <= bar_w_pts * 0.95:
                    ax.text(bar_x, (y + lower) / 2, txt, ha="center", va="center",
                            fontsize=LABEL_SIZE, color=text_color(col), zorder=100)
                else:
                    outside.append((sub, (y + lower) / 2, txt))

            if outside:                               # beside the bar, spread so none overlap
                ylab, crowded = spread([m for _, m, _ in outside], gap * 1.15, gap / 2, ymax - gap / 2)
                if crowded:
                    crowded_bars.append(b)
                for (sub, mid, txt), yl in zip(outside, ylab):
                    col = SUBSTRATE_COLORS.get(sub, "#bbbbbb")
                    ax.plot([right, right + 0.06, right + 0.10], [mid, yl, yl], color=col, lw=0.7,
                            zorder=60, solid_capstyle="round")
                    ax.text(right + 0.12, yl, txt, ha="left", va="center", fontsize=LABEL_SIZE,
                            color=text_color(col), zorder=70,
                            bbox=dict(boxstyle="round,pad=0.18", fc=col, ec="none"))

        ax.set_xticks([i - 0.15 for i in range(len(biomes))])
        ax.set_xticklabels([f"{b}\n(n = {total[b]:,.0f})" for b in biomes],
                           rotation=40, ha="right", fontsize=10)
        ax.set_xlim(x_lo, x_hi)
        ax.set_ylim(0, ymax)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
        ax.tick_params(axis="y", labelsize=9)
        ax.set_facecolor("#f4f4f2")
        ax.grid(axis="y", color="white", lw=1)
        ax.set_axisbelow(True)
        for sp in ax.spines.values():
            sp.set_visible(False)

    axes[0].set_ylabel("% of the category's substrate assignments" if PERCENT else "CAZymes", fontsize=11)
    handles = [plt.Rectangle((0, 0), 1, 1, color=SUBSTRATE_COLORS.get(s, "#bbbbbb")) for s in tab.columns]
    fig.legend(handles, list(tab.columns), title="Substrate group",
               loc="center left", bbox_to_anchor=(0.885, 0.55), frameon=False, fontsize=10, title_fontsize=10)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=DPI, bbox_inches="tight", facecolor="white")

    if crowded_bars:
        print(f"WARNING: outside labels touch on: {crowded_bars}. Increase FIG_HEIGHT.", file=sys.stderr)


if __name__ == "__main__":
    main()
