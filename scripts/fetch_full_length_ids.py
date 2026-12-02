#!/usr/bin/env python3
"""
Read protein_id and full_length from MGnify's mgy_protein_sequences.parquet
over HTTPS, without downloading the file: only these two columns are
transferred (not the sequences), one row group at a time, and only the IDs of
full-length proteins are kept.

Each finished row group is saved in --parts, so:
  - a dropped connection only retries the row group in progress
    (the script waits --wait seconds and reconnects, indefinitely)
  - if the script itself is stopped, rerunning it skips finished row groups
When all row groups are done, the parts are streamed into one file (--out),
which add_protein_totals.py uses as the full-length denominator.

Needs internet access, run inside a screen.

Output (--out, default full_length_ids.parquet): one column, protein_id
Expected: 1,026,207,045 full-length proteins in release 2026_07 (README)
"""

import argparse
import glob
import os
import sys
import threading
import time
from pathlib import Path

import fsspec
import pyarrow.compute as pc
import pyarrow.parquet as pq

PROJECT = Path(__file__).resolve().parents[1]          # .../cazymes
URL = ("https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/"
       "2026_07/mgy_protein_sequences.parquet")
COLS = ["protein_id", "full_length"]


def project_path(p):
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
    ap.add_argument("--parts", default="full_length_parts")
    ap.add_argument("--out", default="full_length_ids.parquet")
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
            ids = t.filter(pc.equal(t["full_length"], True)).select(["protein_id"])
            pq.write_table(ids, f"{part}.tmp")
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

    # Stream all parts into one file (one part in memory at a time)
    total = 0
    writer = None
    for p in parts:
        t = pq.read_table(p)
        if writer is None:
            writer = pq.ParquetWriter(f"{out}.tmp", t.schema)
        writer.write_table(t)
        total += t.num_rows
    writer.close()
    os.replace(f"{out}.tmp", out)
    log(f"wrote {out}: {total:,} full-length proteins")
    log(f"you can now delete {parts_dir}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
