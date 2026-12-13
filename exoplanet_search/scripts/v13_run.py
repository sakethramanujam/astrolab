"""Resumable parallel sector run of the v1.3 USP branch.

  python -m scripts.v13_run --sectors 70 --workers 16 --out /tmp/v13/sector70_usp.csv
  python -m scripts.v13_run --sectors 59,60,61,62,63,64,69 --workers 16 --out-dir /tmp/v13

Screening pass: prewhitening OFF (hits above --s-hit get full-prewhiten
re-runs in a follow-up pass). Rows already in the output CSV are skipped, so
an interrupted run resumes. Rank-2 is off by default (cost); enable with
--rank2 for targeted stars.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import time
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

from exosearch.v13 import search2

_FIELDS = ["tic", "sector", "rank", "period", "t0", "duration", "S", "sde", "depth",
           "depth_err", "n_transits", "cdpp_d", "beta_d", "grid_n", "invert", "prewhiten_n"]


def _tic_of(p: Path):
    m = re.search(r"-0*(\d+)-\d{4}-s_lc\.fits$", p.name)
    return int(m.group(1)) if m else None


def _work(args):
    path, sector, rank2 = args
    tic = _tic_of(Path(path))
    try:
        # kernels.install() inside prepare_usp compiles once per worker process.
        rs = search2.analyse_file(path, mode="usp", max_rank=2 if rank2 else 1, prewhiten_on=False)
        out = []
        for r in rs:
            out.append(dict(tic=tic, sector=sector, rank=r.get("rank"), period=r.get("period"),
                            t0=r.get("t0"), duration=r.get("duration"), S=r.get("S"), sde=r.get("sde"),
                            depth=r.get("depth"), depth_err=r.get("depth_err"),
                            n_transits=r.get("n_transits"), cdpp_d=r.get("cdpp_d"), beta_d=r.get("beta_d"),
                            grid_n=r.get("grid_n"), invert=False,
                            prewhiten_n=r.get("pw_prewhiten_n", 0)))
        return out
    except Exception as e:  # noqa: BLE001 - record and continue the sector
        return [dict(tic=tic, sector=sector, rank=0, period=None, error=str(e)[:160])]


def run_sector(sector, out_path, workers=16, limit=0, rank2=False, chunksize=8):
    lc_dir = Path(f"/media/nfs01/astro_data/tess/s{int(sector):04d}/lc")
    files = sorted(lc_dir.glob("*.fits"))
    if limit:
        files = files[:limit]
    done = set()
    if out_path.exists():
        try:
            prev = pd.read_csv(out_path, usecols=["tic", "rank"])
            done = set(prev[prev["rank"] == 1].tic.dropna().astype(int))
        except Exception:
            done = set()
    todo = [p for p in files if _tic_of(p) not in done]
    print(f"sector {sector}: {len(files)} files, {len(done)} already done, {len(todo)} to run", flush=True)
    new_file = not out_path.exists()
    t0 = time.time()
    n_done = 0
    with open(out_path, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=_FIELDS + ["error"], extrasaction="ignore")
        if new_file:
            w.writeheader()
        with Pool(workers) as pool:
            for rows in pool.imap_unordered(_work, [(str(p), sector, rank2) for p in todo], chunksize=chunksize):
                for r in rows:
                    w.writerow(r)
                fh.flush()
                n_done += 1
                if n_done % 200 == 0:
                    print(f"  sector {sector}: {n_done}/{len(todo)} ({(time.time()-t0):.0f}s, "
                          f"{n_done/max(time.time()-t0,1):.1f} stars/s)", flush=True)
    print(f"sector {sector} done in {time.time()-t0:.0f}s -> {out_path}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sectors", default="70")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--rank2", action="store_true")
    ap.add_argument("--out", default=None, help="output CSV (single sector only)")
    ap.add_argument("--out-dir", default="/tmp/opencode/v13")
    a = ap.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    out_dir = Path(a.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sectors = [int(s) for s in a.sectors.split(",")]
    for sec in sectors:
        out = Path(a.out) if (a.out and len(sectors) == 1) else out_dir / f"sector{sec:04d}_usp_screen.csv"
        run_sector(sec, out, workers=a.workers, limit=a.limit, rank2=a.rank2)


if __name__ == "__main__":
    main()
