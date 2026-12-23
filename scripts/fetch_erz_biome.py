#!/usr/bin/env python3
"""
fetch_erz_biome.py

Read assembly_accession and biome from MGnify's mgy_proteins_metadata.parquet
over HTTPS (without downloading the whole ~500 GB file) and write every
assembly's MGnify biome with its number of protein occurrences. The result
covers all assemblies of the release, not only those with CAZymes.

The file is read one row group (block of rows) at a time, two columns only.
Each finished row group is summarised and saved in --parts, so:
  - a dropped connection only retries the row group in progress
    (the script waits --wait seconds and reconnects, indefinitely)
  - if the script itself is stopped, rerunning it skips finished row groups
When all row groups are done, the parts are merged into --out.

Needs internet access: run it on the login node or any machine with internet,
inside screen or tmux. Relative paths are taken from the project directory
(one level above this script), so it can be run from anywhere.

Output (--out, default erz_biome_mgnify.tsv): assembly_accession, biome, n_occurrences

Requirements:  pip install pyarrow fsspec aiohttp duckdb

Usage
    python3 scripts/fetch_erz_biome.py                 # from ~/cazymes
    python3 fetch_erz_biome.py --workers 3 --wait 30   # from ~/cazymes/scripts
"""

import argparse
import glob
import os
import sys
import threading
import time
from pathlib import Path

import duckdb
import fsspec
import pyarrow.parquet as pq

PROJECT = Path(__file__).resolve().parents[1]          # .../cazymes
URL = ("https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/"
       "2026_07/mgy_proteins_metadata.parquet")
COLS = ["assembly_accession", "biome"]
MERGE_BATCH = 200          # part files read at once when merging (open-file limit)


def project_path(p):
    """Relative paths are taken from the project directory."""
    p = Path(p).expanduser()
    return p if p.is_absolute() else PROJECT / p


def log(msg):
    print(f"{time.strftime('%F %T')}  {msg}", flush=True)


def open_parquet(url, wait):
    """Open the remote parquet file, retrying until the server answers."""
    while True:
        try:
            return pq.ParquetFile(fsspec.open(url, "rb").open(), pre_buffer=True)
        except Exception as e:
            log(f"cannot open file ({type(e).__name__}: {e}); retrying in {wait}s")
            time.sleep(wait)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--url", default=URL)
    ap.add_argument("--parts", default="erz_biome_parts")
    ap.add_argument("--out", default="erz_biome_mgnify.tsv")
    ap.add_argument("--workers", type=int, default=4, help="parallel connections")
    ap.add_argument("--wait", type=int, default=60, help="seconds between retries")
    args = ap.parse_args()

    parts_dir, out = project_path(args.parts), project_path(args.out)
    parts_dir.mkdir(parents=True, exist_ok=True)

    pf = open_parquet(args.url, args.wait)
    n = pf.num_row_groups
    todo = [i for i in range(n) if not (parts_dir / f"rg_{i:06d}.parquet").exists()]
    log(f"{n:,} row groups; {n - len(todo):,} already done; {len(todo):,} to read "
        f"with {args.workers} workers")

    lock = threading.Lock()
    done = [n - len(todo)]

    def worker(k):
        f = None
        for i in todo[k::args.workers]:
            part = parts_dir / f"rg_{i:06d}.parquet"
            while True:
                try:
                    if f is None:
                        f = open_parquet(args.url, args.wait)
                    t = f.read_row_group(i, columns=COLS)
                    break
                except Exception as e:
                    log(f"row group {i}: {type(e).__name__}: {e}; retrying in {args.wait}s")
                    f = None
                    time.sleep(args.wait)
            # one row per (assembly, biome) in this row group, with its count
            g = t.group_by(COLS).aggregate([(COLS[0], "count")])
            pq.write_table(g, f"{part}.tmp")
            os.replace(f"{part}.tmp", part)
            with lock:
                done[0] += 1
                if done[0] % 100 == 0 or done[0] == n:
                    log(f"{done[0]:,}/{n:,} row groups ({100 * done[0] / n:.1f}%)")

    threads = [threading.Thread(target=worker, args=(k,)) for k in range(args.workers)]
    for th in threads:
        th.start()
    for th in threads:
        th.join()

    parts = sorted(glob.glob(str(parts_dir / "rg_*.parquet")))
    if len(parts) < n:
        sys.exit(f"only {len(parts):,}/{n:,} row groups present; rerun to finish")

    # Merge in batches: reading thousands of files at once can exceed the
    # open-file limit.
    con = duckdb.connect()
    con.execute("CREATE TABLE acc (assembly_accession VARCHAR, biome VARCHAR, n BIGINT)")
    for i in range(0, len(parts), MERGE_BATCH):
        lst = ",".join(f"'{p}'" for p in parts[i:i + MERGE_BATCH])
        con.execute(f"INSERT INTO acc SELECT assembly_accession, biome, assembly_accession_count "
                    f"FROM read_parquet([{lst}])")
    tmp = f"{out}.tmp"
    con.execute(f"""
        COPY (SELECT assembly_accession, biome, SUM(n) AS n_occurrences
              FROM acc GROUP BY 1, 2 ORDER BY 1, 2)
        TO '{tmp}' (HEADER, DELIMITER '\t')
    """)
    os.replace(tmp, out)
    a, multi = con.execute("""
        SELECT COUNT(*), COUNT(*) FILTER (WHERE k > 1)
        FROM (SELECT assembly_accession, COUNT(DISTINCT biome) AS k FROM acc GROUP BY 1)
    """).fetchone()
    log(f"wrote {out}: {a:,} assemblies; {multi:,} with more than one biome")
    log(f"you can now delete {parts_dir}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
