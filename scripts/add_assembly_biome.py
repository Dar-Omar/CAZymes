#!/usr/bin/env python3
"""
Add each assembly's MGnify biome, and its habitat category, to the long
CAZyme-assembly table, so every row has one CAZyme, one assembly, one location,
one biome and one category, what the maps need.

Inputs
  --long        dbcan_1071/protein_geo_long.tsv        (from add_geography.py)
  --erz-biome   erz_biome_mgnify.tsv                   (from fetch_erz_biome.py:
                                                        assembly_accession, biome, n_occurrences)
  --categories  dbcan_1071/unique_biomes_aggregated.tsv (from biome_categories.sh:
                                                        biome lineage -> category)
Output
  --out         dbcan_1071/protein_geo_biome_long.tsv  = the long table + "biome" and "category"

If an assembly has more than one biome in MGnify, the one with the most
occurrences is used (none in release 2026_07). Biomes without a category get
"UNMAPPED" and are reported.
"""

import argparse
import atexit
import os
import shutil
import sys
import tempfile
from pathlib import Path

import duckdb

PROJECT = Path(__file__).resolve().parents[1]


def project_path(p):
    """Relative paths are taken from the project directory."""
    p = Path(p).expanduser()
    return p if p.is_absolute() else PROJECT / p


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--long", default="dbcan_1071/protein_geo_long.tsv")
    ap.add_argument("--erz-biome", default="erz_biome_mgnify.tsv")
    ap.add_argument("--categories", default="dbcan_1071/unique_biomes_aggregated.tsv")
    ap.add_argument("--out", default="dbcan_1071/protein_geo_biome_long.tsv")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--memory", default="48GB", help="DuckDB memory limit")
    args = ap.parse_args()

    long_in, erz_biome, categories, out = (project_path(p) for p in (
        args.long, args.erz_biome, args.categories, args.out))
    for path in (long_in, erz_biome, categories):
        if not path.exists():
            sys.exit(f"missing input: {path}")

    # private temp folder for DuckDB, removed on any exit
    tmpdir = tempfile.mkdtemp(prefix="duckdb_tmp_", dir=out.parent)
    atexit.register(shutil.rmtree, tmpdir, True)

    con = duckdb.connect()
    con.execute(f"SET threads={args.threads}")
    con.execute(f"SET memory_limit='{args.memory}'")
    con.execute(f"SET temp_directory='{tmpdir}'")
    con.execute("SET preserve_insertion_order=false")

    # One biome per assembly (the most frequent, if MGnify lists several)
    con.execute(f"""
        CREATE TEMP TABLE eb AS
        SELECT assembly_accession AS erz,
               arg_max(biome, n_occurrences) AS biome,
               COUNT(*)                      AS n_biomes
        FROM read_csv('{erz_biome}', delim='\t', header=true,
                      columns={{'assembly_accession': 'VARCHAR', 'biome': 'VARCHAR',
                               'n_occurrences': 'BIGINT'}})
        GROUP BY 1
    """)

    # Biome lineage -> habitat category (columns Biome and Category)
    con.execute(f"""
        CREATE TEMP TABLE cat AS
        SELECT DISTINCT "Biome" AS biome, "Category" AS category
        FROM read_csv('{categories}', delim='\t', header=true, all_varchar=true)
    """)

    con.execute(f"""
        CREATE TEMP TABLE L AS
        SELECT * FROM read_csv('{long_in}', delim='\t', header=true, all_varchar=true)
    """)

    tmp = f"{out}.tmp"
    con.execute(f"""
        COPY (
            SELECT L.*, eb.biome,
                   CASE WHEN eb.biome IS NULL THEN NULL
                        ELSE COALESCE(cat.category, 'UNMAPPED') END AS category
            FROM L
            LEFT JOIN eb  ON L.assemblies = eb.erz
            LEFT JOIN cat ON eb.biome = cat.biome
            ORDER BY 1, 2
        ) TO '{tmp}' (HEADER, DELIMITER '\t')
    """)
    os.replace(tmp, out)

    # Summary
    multi = con.execute("SELECT COUNT(*) FROM eb WHERE n_biomes > 1").fetchone()[0]
    no_biome = con.execute("""
        SELECT COUNT(DISTINCT assemblies) FROM L WHERE assemblies NOT IN (SELECT erz FROM eb)
    """).fetchone()[0]
    unmapped = con.execute("""
        SELECT DISTINCT eb.biome FROM L JOIN eb ON L.assemblies = eb.erz
        WHERE eb.biome NOT IN (SELECT biome FROM cat) ORDER BY 1
    """).fetchall()
    rows, with_biome, with_both, mappable = con.execute("""
        SELECT COUNT(*),
               COUNT(eb.biome),
               COUNT(*) FILTER (WHERE eb.biome IS NOT NULL AND L.location IS NOT NULL),
               COUNT(DISTINCT L."Gene ID") FILTER (WHERE eb.biome IS NOT NULL
                                                   AND L.location IS NOT NULL)
        FROM L LEFT JOIN eb ON L.assemblies = eb.erz
    """).fetchone()
    con.close()

    print(f"CAZyme-assembly rows                  : {rows:,}")
    print(f"  with a biome                        : {with_biome:,} ({100 * with_biome / rows:.1f}%)")
    print(f"  with a biome and coordinates        : {with_both:,} ({100 * with_both / rows:.1f}%)")
    print(f"CAZymes with >=1 such row (mappable)  : {mappable:,}")
    if multi:
        print(f"note: {multi:,} assemblies have more than one MGnify biome; "
              f"the most frequent was used", file=sys.stderr)
    if no_biome:
        print(f"WARNING: {no_biome:,} of your assemblies have no MGnify biome", file=sys.stderr)
    for (b,) in unmapped:
        print(f"WARNING: biome without a category (UNMAPPED): {b}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
