#!/usr/bin/env python3
"""
Add MGnify-wide protein totals to the per-biome CAZyme table from
biome_categories.sh, so CAZymes can be expressed as a percentage of all
proteins in each biome lineage and each habitat category.

Output columns
  Biome                 MGnify biome lineage
  Proteins              distinct MGnify proteins observed in the lineage
  CAZymes               distinct CAZymes observed in the lineage
  CAZymes %             100 * CAZymes / Proteins
  Category              habitat category
  Proteins category     distinct MGnify proteins in the category (a protein in
                        several lineages of the category counts once)
  Category_CAZymes      distinct CAZymes in the category
  Category_CAZymes %    100 * Category_CAZymes / Proteins category

Proteins are counted by presence, as CAZymes are: once per lineage and once per
category, from mgy_biomes.parquet (one row per protein and lineage). Lineages
of MGnify that contain no CAZymes still count towards their category; they are
assigned with the same prefix rules as biome_categories.sh, and lineages that
match no rule are reported and left out.

Denominator: full-length proteins only (default), because the CAZymes are
full-length proteins. They are read from full_length_ids.parquet (from
fetch_full_length_ids.py; mgy_protein_sequences.parquet also works).
"""

import argparse
import atexit
import os
import shutil
import sys
import tempfile
from pathlib import Path

import duckdb

PROJECT = Path(__file__).resolve().parents[1]          # .../cazymes

# Same fallback rules as biome_categories.sh, for lineages without CAZymes:
# every lineage below a prefix gets its category; the longest prefix wins.
PREFIX = {
    "root:Engineered": "Engineered ecosystems",
    "root:Environmental:Aquatic:Aquaculture": "Aquaculture",
    "root:Environmental:Aquatic:Estuary": "Marine",
    "root:Environmental:Aquatic:Freshwater": "Freshwater",
    "root:Environmental:Aquatic:Marine": "Marine",
    "root:Environmental:Aquatic:Non-marine Saline and Alkaline": "Non-marine saline & alkaline",
    "root:Environmental:Aquatic:Thermal springs": "Thermal springs",
    "root:Environmental:Terrestrial:Soil": "Soil",
    "root:Host-associated:Plants": "Plants",
    "root:Host-associated:Animal:Digestive system": "Animal digestive system",
    "root:Host-associated:Arthropoda:Digestive system": "Animal digestive system",
    "root:Host-associated:Birds:Digestive system": "Bird digestive system",
    "root:Host-associated:Fish:Digestive system": "Fish digestive system",
    "root:Host-associated:Human:Digestive system": "Human digestive system",
    "root:Host-associated:Insecta:Digestive system": "Insect digestive system",
    "root:Host-associated:Mammals:Digestive system": "Mammal digestive system",
    "root:Host-associated:Mammals:Gastrointestinal tract": "Mammal digestive system",
}


def project_path(p):
    p = Path(p).expanduser()
    return p if p.is_absolute() else PROJECT / p


def by_prefix(lineage):
    best = max((p for p in PREFIX if lineage.startswith(p + ":")), key=len, default=None)
    return PREFIX[best] if best else None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--aggregated", default="dbcan_1071/unique_biomes_aggregated.tsv",
                    help="from biome_categories.sh: CAZymes, Biome, Category, Category_CAZymes")
    ap.add_argument("--biomes", default="mgy_biomes.parquet")
    ap.add_argument("--full-length", metavar="PARQUET", default="full_length_ids.parquet",
                    help="full-length proteins: full_length_ids.parquet (fetch_full_length_ids.py) "
                         "or mgy_protein_sequences.parquet")
    ap.add_argument("--all-proteins", action="store_true",
                    help="count all proteins, partial ones included, instead of full-length only")
    ap.add_argument("--out", default="dbcan_1071/unique_biomes_aggregated_proteins.tsv")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--memory", default="48GB", help="DuckDB memory limit")
    ap.add_argument("--temp", help="parent folder for DuckDB spill files (default: next to --out)")
    args = ap.parse_args()

    agg, biomes, out = (project_path(p) for p in (args.aggregated, args.biomes, args.out))
    fl = None if args.all_proteins else project_path(args.full_length)
    for path in [agg, biomes] + ([fl] if fl else []):
        if not path.exists():
            sys.exit(f"missing input: {path}")

    tmpdir = tempfile.mkdtemp(prefix="duckdb_tmp_",
                              dir=project_path(args.temp) if args.temp else out.parent)
    atexit.register(shutil.rmtree, tmpdir, True)

    con = duckdb.connect()
    con.execute(f"SET threads={args.threads}")
    con.execute(f"SET memory_limit='{args.memory}'")
    con.execute(f"SET temp_directory='{tmpdir}'")
    con.execute("SET preserve_insertion_order=false")

    # The CAZyme table from biome_categories.sh
    con.execute(f"""
        CREATE TEMP TABLE agg AS
        SELECT "Biome" AS biome, CAST("CAZymes" AS BIGINT) AS cazymes,
               "Category" AS category, CAST("Category_CAZymes" AS BIGINT) AS category_cazymes
        FROM read_csv('{agg}', delim='\t', header=true, all_varchar=true)
    """)

    # MGnify protein-biome pairs, optionally restricted to full-length proteins
    src = f"read_parquet('{biomes}')"
    if fl:
        # a list of full-length IDs, or the sequence file with its full_length flag
        cols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{fl}')").fetchall()]
        where = "WHERE full_length" if "full_length" in cols else ""
        con.execute(f"""
            CREATE TEMP TABLE fl AS
            SELECT protein_id FROM read_parquet('{fl}') {where}
        """)
        src = f"(SELECT * FROM {src} WHERE protein_id IN (SELECT protein_id FROM fl))"

    # 1) Distinct proteins per lineage (one row per protein and lineage)
    con.execute(f"CREATE TEMP TABLE lin AS SELECT biome, COUNT(*) AS proteins FROM {src} GROUP BY biome")

    # 2) Category of every MGnify lineage: from the CAZyme table, else by prefix rule
    known = dict(con.execute("SELECT biome, category FROM agg").fetchall())
    mapping, by_rule, unmapped = [], [], []
    for b, n in con.execute("SELECT biome, proteins FROM lin ORDER BY biome").fetchall():
        c = known.get(b) or by_prefix(b)
        if c is None:
            unmapped.append((b, n))
            continue
        if b not in known:
            by_rule.append((b, c, n))
        mapping.append((b, c))
    con.execute("CREATE TEMP TABLE map (biome VARCHAR, category VARCHAR)")
    con.executemany("INSERT INTO map VALUES (?, ?)", mapping)

    # 3) Distinct proteins per category (the heavy step)
    con.execute(f"""
        CREATE TEMP TABLE cat AS
        SELECT category, COUNT(*) AS proteins
        FROM (SELECT DISTINCT b.protein_id, m.category
              FROM {src} b JOIN map m USING (biome))
        GROUP BY category
    """)

    # 4) Combine, in the order of the CAZyme table
    tmp = f"{out}.tmp"
    con.execute(f"""
        COPY (
            SELECT a.biome                                        AS "Biome",
                   l.proteins                                     AS "Proteins",
                   a.cazymes                                      AS "CAZymes",
                   round(100.0 * a.cazymes / l.proteins, 4)       AS "CAZymes %",
                   a.category                                     AS "Category",
                   c.proteins                                     AS "Proteins category",
                   a.category_cazymes                             AS "Category_CAZymes",
                   round(100.0 * a.category_cazymes / c.proteins, 4) AS "Category_CAZymes %"
            FROM agg a
            LEFT JOIN lin l USING (biome)
            LEFT JOIN cat c USING (category)
            ORDER BY a.biome
        ) TO '{tmp}' (HEADER, DELIMITER '\t')
    """)
    os.replace(tmp, out)
    missing = con.execute("""
        SELECT COUNT(*) FROM agg WHERE biome NOT IN (SELECT biome FROM lin)
    """).fetchone()[0]
    con.close()

    for b, c, n in by_rule:
        print(f"note: lineage without CAZymes assigned by prefix rule: {b} -> {c} ({n:,} proteins)",
              file=sys.stderr)
    for b, n in unmapped:
        print(f"note: lineage without a category, left out of category totals: {b} ({n:,} proteins)",
              file=sys.stderr)
    if missing:
        print(f"WARNING: {missing} lineage(s) of the CAZyme table not found in {biomes}",
              file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
