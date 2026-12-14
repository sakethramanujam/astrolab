"""Vetting pass for sector-screen USP hits.

For each candidate row (tic, period, S, depth, duration): full-prewhiten USP
re-run, inverted-null re-run, odd/even depths and sine-vs-box R2 — the
discriminators established in docs/V13_VALIDATION_2026-12-13.md.

  python -m scripts.v13_vet_screen --in /tmp/.../sector70_s8_xref.csv --out /tmp/.../vetted.csv
"""
from __future__ import annotations

import argparse
from multiprocessing import Pool

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares

from exosearch.v13 import search2
from exosearch.v11 import settings


def _vet_one(args):
    tic, sector = int(args[0]), int(args[1])
    try:
        path = search2.find_lc(sector, tic)
        cfg = settings.cfg()
        t, f, e, good, meta, dumps = search2.load_star(path)
        tg, fg, eg = t[good], f[good], e[good]
        d = search2.prepare_usp(tg, fg, eg, cfg, prewhiten_on=True)
        r = search2.usp_search(d, dumps, cfg)
        # inverted null on the same prepared footing
        di = search2.prepare_usp(tg, 2.0 - fg, eg, cfg, prewhiten_on=True)
        ri = search2.usp_search(di, dumps, cfg)
        tf, ff, ef = d["flat"]
        P, t0, dur = r["period"], r["t0"], r["duration"]
        st = BoxLeastSquares(tf, ff, dy=ef).compute_stats(P, dur, t0)
        ph = ((tf - t0 + 0.5 * P) % P) - 0.5 * P
        win = np.abs(ph) < max(3 * dur, 0.15 * P)
        tw, fw = tf[win], ff[win] - 1.0
        X = np.column_stack([np.ones_like(tw), np.sin(2 * np.pi * (tw - t0) / P), np.cos(2 * np.pi * (tw - t0) / P)])
        coef, *_ = np.linalg.lstsq(X, fw, rcond=None)
        sine_r2 = 1 - np.var(fw - X @ coef) / np.var(fw)
        box = np.where(np.abs(ph[win]) < dur / 2, -r["depth"], 0.0)
        box_r2 = 1 - np.var(fw - box) / np.var(fw)
        return dict(tic=tic, sector=sector, period_full=P, S_full=r["S"], depth_full=r["depth"],
                    duration_full=dur, inv_period=ri["period"], inv_S=ri["S"],
                    depth_odd=float(st["depth_odd"][0]), depth_even=float(st["depth_even"][0]),
                    depth_odd_err=float(st["depth_odd"][1]), depth_even_err=float(st["depth_even"][1]),
                    sine_r2=float(sine_r2), box_r2=float(box_r2), rstar=meta.get("radius"))
    except Exception as exc:  # noqa: BLE001
        return dict(tic=tic, sector=sector, error=str(exc)[:160])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--sector", type=int, default=70)
    a = ap.parse_args()
    df = pd.read_csv(a.inp)
    if "sector" in df.columns:  # pooled multi-sector input: vet each TIC once, at its best-S sector
        df = df.sort_values("S", ascending=False).drop_duplicates("tic")
        jobs = [(int(t), int(s)) for t, s in zip(df.tic, df.sector)]
    else:
        jobs = [(int(t), a.sector) for t in df.tic]
    with Pool(a.workers) as pool:
        rows = pool.map(_vet_one, jobs)
    out = pd.DataFrame(rows)
    m = df.merge(out, on="tic", suffixes=("", "_vet"), how="left")
    m.to_csv(a.out, index=False)
    ok = m.dropna(subset=["S_full"])
    oe_sig = (np.abs(ok.depth_odd - ok.depth_even) /
              np.hypot(ok.depth_odd_err, ok.depth_even_err)).fillna(0)
    passed = ok[(ok.S_full >= 11) & (ok.inv_S < ok.S_full) & (oe_sig < 3) & (ok.box_r2 > ok.sine_r2)]
    print(f"vetted {len(df)} -> full-S>=11 & beats inverted & odd/even<3sig & box>sine: {len(passed)}")
    cols = ["tic", "period", "S", "depth", "period_full", "S_full", "inv_S", "depth_odd", "depth_even", "sine_r2", "box_r2"]
    print(passed[cols].to_string(index=False) if len(passed) else "(none)")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
