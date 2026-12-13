"""v1.3 search tracks that the registered v1.1/v1.2 search structurally cannot do.

Hypothesis (docs/V13_PLAN_2026-12-13.md, T1/T3): a native-cadence USP branch
(P in [0.18, 1] d, short durations, 0.3 d biweight) and an iterative
mask-and-research loop recover (a) P<0.5 d planets excluded by the registered
0.5 d grid floor and 1 h duration floor, and (b) second planets discarded by
one-best-peak-per-star storage.

  python -m exosearch.v13.search2 --tic 258804746 --sector 70 --mode usp
  python -m exosearch.v13.search2 --tic 262715204 --sector 70 --mode iter
  python -m exosearch.v13.search2 --tic ... --mode usp --invert   # null test

Modes:
  usp   : 2-min cadence (no 10-min binning), prewhiten >5 c/d, biweight 0.3 d,
          frequency-uniform grid, durations 0.36-2.4 h.
  iter  : registered v1.1 search (pipeline.analyse) iterated: mask accepted
          transits at +-mask_mult*T14, re-search, harmonic dedup vs accepted.
Both return rows with an exact-box S (v11.search.exact_box) so nulls and
injections calibrate the same statistic that is reported.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares

from .. import bls as bls10
from .. import lightcurve
from ..v11 import kernels, pipeline, search as search11, settings, vet11
from ..v11.prewhiten import prewhiten

USP_DURATIONS = np.array([0.015, 0.02, 0.03, 0.04, 0.06, 0.08, 0.10])  # d, 0.36-2.4 h
USP_PMIN, USP_PMAX = 0.18, 1.0


def usp_period_grid(t, q_est=0.08):
    """Frequency-uniform grid: df = 0.25*q/T keeps phase drift < q/4 over the baseline."""
    t = np.asarray(t, float)
    baseline = float(t.max() - t.min())
    df = max(0.25 * q_est / baseline, 1e-9)
    freqs = np.arange(1.0 / USP_PMAX, 1.0 / USP_PMIN, df)
    return np.sort(1.0 / freqs)


def load_star(path):
    """(t, f, e, good, meta, dumps) on good cadences, flux median-normalised (as pipeline.load)."""
    t, f, e, q, meta = lightcurve.load_spoc_raw(path)
    good = lightcurve.good_mask(f, e, q)
    med = np.nanmedian(f[good])
    dumps = vet11.dump_times(t, q, 32)
    return t, f / med, e / med, good, meta, dumps


def prepare_usp(t, f, e, cfg, window=0.3):
    """Prewhiten (>5 c/d, comb-guarded) + biweight detrend at USP-matched window; NO binning."""
    kernels.install()
    f2, pwlog = prewhiten(t, f, cfg["prewhiten"], None)
    tf, ff, ef, _, _ = lightcurve.detrend(t, f2, e, window=window, gap_trim=0.3)
    tb, fb, eb = lightcurve.bin_lc(tf, ff, ef, minutes=2.0)  # ~native cadence, uniform grid
    return dict(flat=(tf, ff, ef), binned=(tb, fb, eb), pw=pwlog)


def bls_best(tb, fb, tflat, fflat, periods, durations, dumps=None, window_d=0.1):
    """BLS scan (snr objective, CDPP-scaled errors) + exact-box S at the best peak.

    Mirrors v11.search's statistic: S = depth_exact*sqrt(N_tr)/CDPP_D * sqrt(1-D/P)
    (no beta treatment: beta=1 rows are calibrated by their own nulls in validation).
    Returns (best_row, sde)."""
    _, _, prof = bls10.noise_profile(tflat, fflat, durations)
    bin_d = float(np.median(np.diff(tb))) if len(tb) > 1 else 0.0014
    best, smax_all = None, np.full(len(periods), -np.inf)
    for D in durations:
        D = float(D)
        cd, beta = prof[D]
        if not (np.isfinite(cd) and cd > 0):
            continue
        dy = np.full(tb.size, cd * np.sqrt(max(D / bin_d, 1.0)))
        r = BoxLeastSquares(tb, fb, dy=dy).power(periods, [D], objective="snr", method="fast")
        p = np.nan_to_num(np.asarray(r.power, float), nan=-np.inf)
        smax_all = np.maximum(smax_all, p)
        i = int(np.argmax(p))
        Pg, t0 = float(periods[i]), float(r.transit_time[i])
        eb_ = search11.exact_box(tb, fb, np.full(tb.size, bin_d), Pg, t0, D, dumps, window_d)
        # exact_box needs per-point errors only for weights; flat weights == unweighted means here,
        # so recompute with the real error array passed by caller via closure-free path below.
        cand = dict(period=Pg, t0=t0, duration=D, S_scan=float(p[i]), cdpp_d=float(cd), beta_d=float(beta), _idx=i)
        if best is None or cand["S_scan"] > best["S_scan"]:
            best = cand
    if best is None:
        raise ValueError("no valid BLS peak")
    sde = float(bls10.sde(np.where(np.isfinite(smax_all), smax_all, 0.0))[0])
    return best, sde


def exact_s(tb, fb, eb, best, dumps=None, window_d=0.1):
    """Recompute exact-box S with real errors at a BLS peak (dump epochs removed)."""
    Pg, t0, D = best["period"], best["t0"], best["duration"]
    r = search11.exact_box(tb, fb, eb, Pg, t0, D, dumps, window_d)
    s_ex = r["depth"] * np.sqrt(r["n_tr"]) / best["cdpp_d"] if r["n_tr"] > 0 and np.isfinite(r["depth"]) else 0.0
    s = float(s_ex * np.sqrt(max(1.0 - D / Pg, 0.0)))
    return dict(S=s, S_exact=float(s_ex), depth_exact=float(r["depth"]), n_tr=float(r["n_tr"]),
                n_epochs=int(r["n_epochs"]), n_dump_epochs=int(r["n_dump_epochs"]))


def usp_search(d, dumps=None, cfg=None):
    tf, ff, ef = d["flat"]
    tb, fb, eb = d["binned"]
    periods = usp_period_grid(tb)
    best, sde = bls_best(tb, fb, tf, ff, periods, USP_DURATIONS, dumps)
    row = dict(best)
    row.pop("_idx", None)
    row.update(exact_s(tb, fb, eb, best, dumps))
    st = BoxLeastSquares(tb, fb, dy=eb).compute_stats(row["period"], row["duration"], row["t0"])
    row.update(depth=float(st["depth"][0]), depth_err=float(st["depth"][1]),
               n_transits=int(np.sum(np.asarray(st["per_transit_count"]) > 0)), sde=sde,
               grid_n=int(len(periods)))
    return row


def mask_transits(t, period, t0, duration, mult=1.5):
    """Boolean keep-mask removing cadences within +-mult*T14/2... +-mult*duration of centres
    (total masked width = 2*mult*duration)."""
    ph = ((t - t0 + 0.5 * period) % period) - 0.5 * period
    return np.abs(ph) > mult * duration


def harmonic_of(p_new, accepted_periods, tol=0.01):
    """Harmonic k (p_new*k ~ accepted) if p_new aliases an accepted period, else None."""
    for pa in accepted_periods:
        for k in (1.0, 2.0, 0.5, 3.0, 1 / 3.0):
            if pa and abs(p_new * k / pa - 1.0) < tol:
                return k
    return None


def inject_model(t, P, depth, t0, duration):
    """Box transit model (validation injections only; depth/duration are the truth to recover)."""
    ph = ((t - t0 + 0.5 * P) % P) - 0.5 * P
    m = np.ones_like(t, float)
    m[np.abs(ph) < duration / 2] = 1.0 - depth
    return m


def analyse_file(path, mode="usp", invert=False, job_extra=None, cfg=None, max_rank=3,
                 s_min=(5.0, 5.0, 5.0), mask_mult=1.5, inject=None):
    """Run one search track on one SPOC FITS file -> list of row dicts (rank-ordered).

    inject: optional dict(P, depth, t0_frac, duration) multiplying the good-cadence flux
    by a box model before detrending (validation only)."""
    cfg = cfg or settings.cfg()
    t, f, e, good, meta, dumps = load_star(path)
    tg, fg, eg = t[good], f[good], e[good]
    if inject:
        t0i = float(tg.min() + inject.get("t0_frac", 0.37) * inject["P"])
        fg = fg * inject_model(tg, inject["P"], inject["depth"], t0i, inject["duration"])
    if invert:  # inverted null: transits become brightenings, systematics survive flipped
        fg = 2.0 - fg
    base = dict(fname=Path(path).name, tic=meta.get("tic"), sector=meta.get("sector"),
                mode=mode, invert=bool(invert))
    rows = []
    if mode == "usp":
        d = prepare_usp(tg, fg, eg, cfg)
        r = usp_search(d, dumps, cfg)
        r.update(base, rank=1)
        r.update({f"pw_{k}": v for k, v in d["pw"].items() if k != "prewhiten_terms"})
        rows.append(r)
        # rank-2 within the USP branch: mask rank-1 transits, re-search
        if max_rank > 1 and r["S"] >= s_min[0]:
            keepf = mask_transits(d["flat"][0], r["period"], r["t0"], r["duration"], mask_mult)
            keepb = mask_transits(d["binned"][0], r["period"], r["t0"], r["duration"], mask_mult)
            if keepf.mean() < 0.5 or keepb.mean() < 0.5:
                return rows  # mask would eat the light curve (duration ~ period); no rank-2
            d2 = dict(flat=tuple(x[keepf] for x in d["flat"]), binned=tuple(x[keepb] for x in d["binned"]), pw=d["pw"])
            r2 = usp_search(d2, dumps, cfg)
            harm = harmonic_of(r2["period"], [r["period"]])
            r2.update(base, rank=2, parent_period=r["period"], harmonic_vs_parent=harm,
                      duty_cycle_lost=float(1.0 - keepf.mean()))
            rows.append(r2)
        return rows
    if mode == "iter":
        job = dict(key="v13", tic=int(meta.get("tic", 0)), sector=int(meta.get("sector", 0)),
                   cfg=cfg, cfg_inj={}, primary="b", prov={}, rho=None, beta_prior=None,
                   radius=meta.get("radius"), tmag=meta.get("tmag"), teff=meta.get("teff"),
                   logg=meta.get("logg"), ruwe=None, nss=None, e_rad=None, holdout=False)
        if job_extra:
            job.update(job_extra)
        d = pipeline.prepare(tg, fg, eg, cfg, prewhiten_on=True, comb_guard=None)
        accepted = []
        cur = d
        for rank in range(1, max_rank + 1):
            r = pipeline.analyse(cur, job, meta, dumps, "b", cap=True, deep=False)
            harm = harmonic_of(r["P_grid"], accepted) if accepted else None
            row = dict(base, rank=rank, period=float(r["P_grid"]), t0=float(r["t0"]),
                       duration=float(r["duration"]), S=float(r["S"]), depth=float(r["depth"]),
                       n_transits=int(r["n_transits"]), flags=r.get("flags"),
                       passed_screens=bool(r["passed_screens"]), harmonic_vs_parent=harm)
            rows.append(row)
            if r["S"] < s_min[min(rank - 1, len(s_min) - 1)] or harm is not None and rank > 1:
                break
            accepted.append(float(r["P_grid"]))
            if rank == max_rank:
                break
            tf, ff, ef = cur["flat"]
            tb, fb, eb = cur["binned"]
            kf = mask_transits(tf, r["P_grid"], r["t0"], r["duration"], mask_mult)
            kb = mask_transits(tb, r["P_grid"], r["t0"], r["duration"], mask_mult)
            if kf.mean() < 0.5 or kb.mean() < 0.5:
                break
            cur = dict(flat=(tf[kf], ff[kf], ef[kf]), binned=(tb[kb], fb[kb], eb[kb]), pw=cur["pw"])
        return rows
    raise ValueError(f"unknown mode {mode!r}")


def find_lc(sector, tic):
    from .. import batch
    # batch.lc_path needs a manifest fname; fall back to globbing the local sector dir.
    d = Path("/media/nfs01/astro_data/tess") / f"s{int(sector):04d}" / "lc"
    hits = sorted(p for p in d.glob("*.fits") if f"-{int(tic):016d}-" in p.name)
    if not hits:
        raise FileNotFoundError(f"TIC {tic} sector {sector}: no local FITS under {d}")
    return hits[0]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sector", type=int, required=True)
    ap.add_argument("--tic", required=True, help="comma-separated TICs")
    ap.add_argument("--mode", choices=["usp", "iter"], default="usp")
    ap.add_argument("--invert", action="store_true", help="inverted-null run (validation)")
    ap.add_argument("--max-rank", type=int, default=3)
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    rows = []
    for tic in a.tic.split(","):
        tic = int(tic)
        path = find_lc(a.sector, tic)
        for r in analyse_file(path, mode=a.mode, invert=a.invert, max_rank=a.max_rank):
            r = {**r, "tic": tic, "sector": a.sector}
            rows.append(r)
            print(json.dumps({k: r.get(k) for k in ("tic", "rank", "period", "S", "duration", "depth", "n_transits", "sde", "flags", "harmonic_vs_parent")}, default=str))
    if a.out:
        pd.DataFrame(rows).to_csv(a.out, index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
