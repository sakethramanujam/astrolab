"""Centroid (difference-image) vetting for pooled vetted USP candidates.

For each candidate row: full USP re-run at its best sector to get (P, t0, dur),
fetch that sector's TPF from MAST, run deepvet.centroid_test, and apply the
deepvet flags rule (fail if offset >0.5 px at >3 sigma, or darkest pixel
>1.5 px from target). EB-catalogue members (Kostov/Prša) are excluded first.

  python -m scripts.v13_centroid_pass --in allsectors_pass133.csv --out centroid.csv
"""
from __future__ import annotations

import argparse
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

from exosearch import deepvet
from exosearch.v13 import search2
from exosearch.v11 import settings

CAT = Path("/media/nfs01/astro_data/tess/catalogs")


def _eb_sets():
    k = pd.read_csv(CAT / "kostov2025" / "kostov2025_tics_sectors_59-64_69_70.csv")
    p = pd.read_csv(CAT / "tess_ebs_prsa2022.csv")
    return (set(pd.to_numeric(k.tic, errors="coerce").dropna().astype(int)),
            set(pd.to_numeric(p.TIC, errors="coerce").dropna().astype(int)))


def one(args):
    tic, sector = int(args[0]), int(args[1])
    try:
        cfg = settings.cfg()
        t, f, e, good, meta, dumps = search2.load_star(search2.find_lc(sector, tic))
        d = search2.prepare_usp(t[good], f[good], e[good], cfg, prewhiten_on=True)
        r = search2.usp_search(d, dumps, cfg)
        tpf = deepvet.fetch_tpf(sector, Path(search2.find_lc(sector, tic)).name)
        res = deepvet.centroid_test(str(tpf), r["period"], r["t0"], r["duration"])
        off, sig = res.get("centroid_offset_px", np.nan), res.get("centroid_offset_sigma", np.nan)
        peak = res.get("diff_peak_dist_px", np.nan)
        fail = bool((off > 0.5 and sig > 3) or peak > 1.5)
        return dict(tic=tic, sector=sector, period_full=r["period"], t0=r["t0"], duration=r["duration"],
                    offset_px=off, offset_sigma=sig, peak_dist_px=peak, centroid_pass=not fail,
                    diff_peak_snr=res.get("diff_peak_snr"))
    except Exception as exc:  # noqa: BLE001
        return dict(tic=tic, sector=sector, centroid_pass=False, error=f"{type(exc).__name__}: {exc}"[:160])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    df = pd.read_csv(a.inp)
    ks, ps = _eb_sets()
    before = len(df)
    df = df[~df.tic.astype(int).isin(ks | ps)]
    print(f"EB-catalogue exclusion: {before} -> {len(df)}")
    jobs = [(int(t), int(s)) for t, s in zip(df.tic, df.sector)]
    with Pool(a.workers) as pool:
        rows = pool.map(one, jobs)
    out = pd.DataFrame(rows)
    m = df.merge(out, on="tic", suffixes=("", "_c"), how="left")
    m.to_csv(a.out, index=False)
    ok = out[out.centroid_pass == True]  # noqa: E712
    print(f"centroid pass: {len(ok)} of {len(out)}")
    print(ok[["tic", "sector", "period_full", "offset_px", "offset_sigma", "peak_dist_px"]].to_string(index=False))
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
