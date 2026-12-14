"""Deep vetting of the 9 sector-70 vetted USP candidates.

Per candidate:
  * Kostov+2025 EB membership (local table) and Prša+2022 EB period match;
  * multi-sector confirmation: forced exact-box depth at the S70 ephemeris in
    every other local sector (59-64, 69) whose LC exists;
  * difference-image centroid test on the S70 TPF (downloads from MAST; recorded
    unavailable on failure — never guessed).

  python -m scripts.v13_deepvet_candidates --in vetted.csv --out deepvet.csv
"""
from __future__ import annotations

import argparse
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares

from exosearch import bls as bls10
from exosearch import config
from exosearch.v13 import search2
from exosearch.v11 import settings

SECTORS = [59, 60, 61, 62, 63, 64, 69, 70]
CAT = Path("/media/nfs01/astro_data/tess/catalogs")


def eb_checks(tic, period):
    out = dict(kostov_eb=False, kostov_sectors="", prsa_eb=False, prsa_period=np.nan)
    try:
        k = pd.read_csv(CAT / "kostov2025" / "kostov2025_tics_sectors_59-64_69_70.csv")
        hit = k[pd.to_numeric(k.tic, errors="coerce") == tic]
        if len(hit):
            out["kostov_eb"] = True
            out["kostov_sectors"] = ";".join(str(x) for x in hit.sectors_in_59_64_69_70 if False) if False else str(hit.iloc[0].to_dict())
    except Exception as e:
        out["kostov_eb"] = f"err:{e}"
    try:
        p = pd.read_csv(CAT / "tess_ebs_prsa2022.csv")
        hit = p[pd.to_numeric(p.TIC, errors="coerce") == tic]
        if len(hit):
            out["prsa_eb"] = True
            out["prsa_period"] = float(hit.iloc[0]["Per"])
    except Exception:
        pass
    return out


def forced_sector(tic, sector, P, t0, dur):
    """Exact-box depth at fixed ephemeris in one sector -> (depth, depth_err, n_tr, S_fixed)."""
    try:
        path = search2.find_lc(sector, tic)
    except FileNotFoundError:
        return dict(sector=sector, present=False)
    cfg = settings.cfg()
    t, f, e, good, meta, dumps = search2.load_star(path)
    d = search2.prepare_usp(t[good], f[good], e[good], cfg, prewhiten_on=True)
    tb, fb, eb = d["binned"]
    tf, ff, ef = d["flat"]
    st = BoxLeastSquares(tb, fb, dy=eb).compute_stats(P, dur, t0)
    _, cdpp_prof = None, None
    _, _, prof = bls10.noise_profile(tf, ff, [dur])
    cd = prof[float(dur)][0]
    depth, derr = float(st["depth"][0]), float(st["depth"][1])
    ntr = search2_exact_ntr(tb, P, t0, dur)
    s_fixed = depth * np.sqrt(max(ntr, 0)) / cd if cd and np.isfinite(cd) else np.nan
    return dict(sector=sector, present=True, depth=depth, depth_err=derr, n_tr=ntr,
                S_fixed=float(s_fixed), cdpp=float(cd) if cd == cd else np.nan)


def search2_exact_ntr(tb, P, t0, dur):
    from exosearch.v11 import search as s11
    bin_d = float(np.median(np.diff(tb))) if len(tb) > 1 else 0.0014
    return s11.exact_box(tb, np.ones_like(tb), np.ones_like(tb), P, t0, dur, None)["n_tr"]


def centroid_check(tic, sector, P, t0, dur):
    try:
        from exosearch import deepvet
        lc = search2.find_lc(sector, tic)
        tpf = deepvet.fetch_tpf(sector, Path(lc).name)
        res = deepvet.centroid_test(str(tpf), P, t0, dur)
        return dict(centroid_ok=True, centroid=str(res)[:300])
    except Exception as e:  # noqa: BLE001
        return dict(centroid_ok=False, centroid=f"unavailable: {type(e).__name__}: {e}"[:200])


def vet_one(row):
    tic = int(row["tic"])
    P, dur = float(row["period_full"]), float(row["duration_full"])
    # t0 from a fresh full run (vetted csv has no t0 column)
    cfg = settings.cfg()
    t, f, e, good, meta, dumps = search2.load_star(search2.find_lc(70, tic))
    d = search2.prepare_usp(t[good], f[good], e[good], cfg, prewhiten_on=True)
    r = search2.usp_search(d, dumps, cfg)
    t0 = r["t0"]
    out = dict(tic=tic, period=P, t0=t0, duration=dur, **eb_checks(tic, P))
    secs = []
    for sec in SECTORS:
        fs = forced_sector(tic, sec, P, t0, dur)
        secs.append(fs)
    det = [s for s in secs if s.get("present")]
    sig = [s for s in det if s.get("depth_err") and s["depth"] / s["depth_err"] > 3]
    out["sectors_present"] = ",".join(str(s["sector"]) for s in det)
    out["sectors_detected"] = ",".join(str(s["sector"]) for s in sig)
    out["n_sectors_detected"] = len(sig)
    out["sector_detail"] = "; ".join(
        f"S{s['sector']}:{(s['depth']*1e6):.0f}+/-{(s['depth_err']*1e6):.0f}ppm" if s.get("present") else f"S{s['sector']}:absent"
        for s in secs)
    out.update(centroid_check(tic, 70, P, t0, dur))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args()
    df = pd.read_csv(a.inp)
    ok = df.dropna(subset=["S_full"])
    sig = (np.abs(ok.depth_odd - ok.depth_even) / np.hypot(ok.depth_odd_err, ok.depth_even_err)).fillna(0)
    passed = ok[(ok.S_full >= 11) & (ok.inv_S < ok.S_full) & (sig < 3) & (ok.box_r2 > ok.sine_r2)]
    print(f"{len(passed)} vetted candidates to deep-vet")
    jobs = passed.to_dict("records")
    with Pool(a.workers) as pool:
        rows = pool.map(vet_one, jobs)
    out = pd.DataFrame(rows)
    out.to_csv(a.out, index=False)
    print(out.to_string(index=False))
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
