#!/usr/bin/env python3
"""
Input files for the Sankey diagram (Figure 1A): panel (left) -> habitat
category (right), from the per-CAZyme Category column added after
biome_categories.sh.

A CAZyme counts once in every category it belongs to, and once in every panel
(so a CAZyme in both Human and Mammal digestive systems counts once for
Host-associated). Excluded, UNMAPPED and empty categories are left out.

Outputs (in dbcan_1071/ by default)
  sankey.tsv        panel, category, cazymes   (distinct CAZymes per category)
  panel_totals.tsv  panel, cazymes             (distinct CAZymes per panel)
"""

import argparse
import sys
from collections import Counter
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]

PANELS = ["Host-associated", "Aquatic", "Engineered", "Terrestrial"]

CATEGORY_PANEL = {
    "Human digestive system":       "Host-associated",
    "Mammal digestive system":      "Host-associated",
    "Bird digestive system":        "Host-associated",
    "Fish digestive system":        "Host-associated",
    "Insect digestive system":      "Host-associated",
    "Animal digestive system":      "Host-associated",
    "Human other body sites":       "Host-associated",
    "Plants":                       "Host-associated",
    "Other host-associated":        "Host-associated",
    "Marine":                       "Aquatic",
    "Freshwater":                   "Aquatic",
    "Thermal springs":              "Aquatic",
    "Non-marine saline & alkaline": "Aquatic",
    "Aquaculture":                  "Aquatic",
    "Engineered ecosystems":        "Engineered",
    "Soil":                         "Terrestrial",
}
SKIP = {"", "-", "Excluded", "UNMAPPED"}


def project_path(p):
    p = Path(p).expanduser()
    return p if p.is_absolute() else PROJECT / p


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="infile",
                    default="dbcan_1071/overview_2_substrates_group_biomes_category.tsv")
    ap.add_argument("--out", default="dbcan_1071/sankey.tsv")
    ap.add_argument("--totals", default="dbcan_1071/panel_totals.tsv")
    args = ap.parse_args()

    infile, out, totals_out = (project_path(p) for p in (args.infile, args.out, args.totals))
    if not infile.exists():
        sys.exit(f"missing input: {infile}")

    cat_n, panel_n, unknown = Counter(), Counter(), Counter()
    with open(infile) as fh:
        header = next(fh).rstrip("\n").split("\t")
        if "Category" not in header:
            sys.exit(f"{infile} has no Category column")
        col = header.index("Category")
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            cats = {c.strip() for c in fields[col].split(";")} - SKIP
            panels = set()
            for c in cats:
                if c in CATEGORY_PANEL:
                    cat_n[c] += 1
                    panels.add(CATEGORY_PANEL[c])
                else:
                    unknown[c] += 1
            for p in panels:
                panel_n[p] += 1

    rows = sorted(cat_n.items(), key=lambda kv: (PANELS.index(CATEGORY_PANEL[kv[0]]), -kv[1]))
    with open(f"{out}.tmp", "w") as fh:
        fh.write("panel\tcategory\tcazymes\n")
        for c, n in rows:
            fh.write(f"{CATEGORY_PANEL[c]}\t{c}\t{n}\n")
    Path(f"{out}.tmp").replace(out)

    with open(f"{totals_out}.tmp", "w") as fh:
        fh.write("panel\tcazymes\n")
        for p in PANELS:
            if panel_n[p]:
                fh.write(f"{p}\t{panel_n[p]}\n")
    Path(f"{totals_out}.tmp").replace(totals_out)

    for c, n in unknown.items():
        print(f"WARNING: category without a panel (add to CATEGORY_PANEL): {c} ({n:,} CAZymes)",
              file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
