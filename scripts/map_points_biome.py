#!/usr/bin/env python3
"""
Count distinct CAZymes per habitat category and sampling location, for world
maps with one map per panel and dots coloured by category.

Categories are the habitat categories of biome_categories.sh (the "category"
column added by add_assembly_biome.py), so the maps match the category counts.
Panels group the categories by the top of the assembly's MGnify biome lineage:
  root:Host-associated:...           -> Host-associated
  root:Engineered:...                -> Engineered
  root:Environmental:Aquatic:...     -> Aquatic
  root:Environmental:Terrestrial:... -> Terrestrial
Rows in the "Excluded" category (unclassified, mixed or unspecified habitats),
without a category, or without valid coordinates are left out.

Counts are distinct CAZymes per (panel, category, grid cell): a CAZyme counts
once per place, but can count at several places and in several categories.
Coordinates are rounded to a grid of --grid degrees.

By default every category keeps its own name. With --top N, only the N
categories with the most CAZymes in each panel keep their name and the rest are
merged into "Other".

Output (--out): panel, category, category_rank, lat, lon, cazymes
(category_rank orders the legend within a panel; "Other" is last)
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
    ap.add_argument("--long", default="dbcan_1071/protein_geo_biome_long.tsv")
    ap.add_argument("--out", default="dbcan_1071/map_points_biome.tsv")
    ap.add_argument("--grid", type=float, default=1.0,
                    help="grid size in degrees; 0 keeps exact coordinates")
    ap.add_argument("--top", type=int, default=0,
                    help="named categories per panel, the rest become Other; 0 keeps all")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--memory", default="48GB", help="DuckDB memory limit")
    args = ap.parse_args()

    long_in, out = project_path(args.long), project_path(args.out)
    if not long_in.exists():
        sys.exit(f"missing input: {long_in}")

    # private temp folder for DuckDB, removed on any exit
    tmpdir = tempfile.mkdtemp(prefix="duckdb_tmp_", dir=out.parent)
    atexit.register(shutil.rmtree, tmpdir, True)

    con = duckdb.connect()
    con.execute(f"SET threads={args.threads}")
    con.execute(f"SET memory_limit='{args.memory}'")
    con.execute(f"SET temp_directory='{tmpdir}'")
    con.execute("SET preserve_insertion_order=false")

    g = args.grid
    lat_re, lon_re = "^ *([0-9.]+) *([NS])", "([0-9.]+) *([EW]) *$"
    rnd = (lambda c: f"ROUND({c} / {g}) * {g} + 0.0") if g > 0 else (lambda c: c)   # + 0.0 turns -0.0 into 0.0

    # One row per (CAZyme, assembly) with panel, category and coordinates
    con.execute(f"""
        CREATE TEMP TABLE occ AS
        WITH p AS (
            SELECT "Gene ID" AS gid, category,
                   string_split(biome, ':') AS b,
                   TRY_CAST(regexp_extract(location, '{lat_re}', 1) AS DOUBLE)
                     * CASE regexp_extract(location, '{lat_re}', 2) WHEN 'S' THEN -1 ELSE 1 END AS lat,
                   TRY_CAST(regexp_extract(location, '{lon_re}', 1) AS DOUBLE)
                     * CASE regexp_extract(location, '{lon_re}', 2) WHEN 'W' THEN -1 ELSE 1 END AS lon
            FROM read_csv('{long_in}', delim='\t', header=true, all_varchar=true)
            WHERE biome IS NOT NULL AND location IS NOT NULL
              AND category IS NOT NULL AND category NOT IN ('Excluded', 'UNMAPPED')
        )
        SELECT gid,
               CASE WHEN b[2] IN ('Host-associated', 'Engineered') THEN b[2]
                    WHEN b[2] = 'Environmental' THEN b[3] END AS panel,
               category AS cat,
               {rnd('lat')} AS lat, {rnd('lon')} AS lon
        FROM p
        WHERE lat IS NOT NULL AND lon IS NOT NULL
          AND abs(lat) <= 90 AND abs(lon) <= 180
    """)
    con.execute("DELETE FROM occ WHERE panel IS NULL")

    # Rank categories within each panel by distinct CAZymes
    con.execute("""
        CREATE TEMP TABLE ranks AS
        SELECT panel, cat, COUNT(DISTINCT gid) AS n,
               row_number() OVER (PARTITION BY panel ORDER BY COUNT(DISTINCT gid) DESC, cat) AS r
        FROM occ GROUP BY 1, 2
    """)

    top = args.top if args.top > 0 else 10**9
    named = f"r.r <= {top}"
    tmp = f"{out}.tmp"
    con.execute(f"""
        COPY (
            SELECT o.panel,
                   CASE WHEN {named} THEN o.cat ELSE 'Other' END   AS category,
                   CASE WHEN {named} THEN r.r ELSE {top} + 1 END   AS category_rank,
                   o.lat, o.lon,
                   COUNT(DISTINCT o.gid)                           AS cazymes
            FROM occ o JOIN ranks r USING (panel, cat)
            GROUP BY 1, 2, 3, 4, 5
            ORDER BY 1, 3, cazymes DESC
        ) TO '{tmp}' (HEADER, DELIMITER '\t')
    """)
    os.replace(tmp, out)

    # Summary: CAZymes and map dots per panel and category
    rows = con.execute(f"""
        SELECT o.panel,
               CASE WHEN {named} THEN o.cat ELSE 'Other' END AS category,
               MIN(CASE WHEN {named} THEN r.r ELSE {top} + 1 END) AS k,
               COUNT(DISTINCT o.gid), COUNT(DISTINCT (o.lat, o.lon))
        FROM occ o JOIN ranks r USING (panel, cat)
        GROUP BY 1, 2 ORDER BY 1, 3
    """).fetchall()
    con.close()

    print(f"{'panel':<17}{'category':<38}{'CAZymes':>12}{'dots':>8}")
    for panel, cat, _, n, dots in rows:
        print(f"{panel:<17}{cat[:37]:<38}{n:>12,}{dots:>8,}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
