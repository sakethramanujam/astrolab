"""Simulate/fit the possible candidates from the v1.3 USP screening.

For each candidate: (1) fit three competing models to the phase-folded,
detrended light curve near transit — batman transit (grid over b, a/R*),
single sine at P, and EB-at-2P (two boxes at 2P) — and compare chi2;
(2) report odd/even depths and implied Rp; (3) forward-simulate the best
transit fit into a quiet host star and check the USP branch recovers it.

  python -m scripts.v13_simulate --out /tmp/opencode/v13/simulations.csv
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares

from exosearch import density, stellar
from exosearch.v13 import search2
from exosearch.v11 import settings

CANDIDATES = [  # tic, label, period (d), t0, duration (d) — from screening/validation runs
    (14226699, "v13 cand TIC 14226699 (5-sector)", 0.34987, 3209.29, 0.03),
    (257218673, "v13 cand TIC 257218673 (3-sector)", 0.27750, 3209.05, 0.03),
    (346539090, "v13 cand TIC 346539090 (3-sector)", 0.47472, 3209.71, 0.08),
    (435880578, "v13 cand TIC 435880578 (4-sector)", 0.96941, 3209.67, 0.04),
    (467783290, "v13 cand TIC 467783290 (3-sector)", 0.72947, 3209.23, 0.06),
    (258804746, "TOI-2431 b (control)", 0.22420, 3209.0, 0.03),
    (301235044, "K2-141/6835 (control)", 0.28037, 3209.0, 0.04),
    (4619242, "field top hit (EB suspect)", 0.71707, 3209.68, 0.06),
    (5796540, "field S=12.1", 0.22869, 3209.0, 0.10),
    (346537908, "field S=11.6", 0.25346, 3209.0, 0.10),
    (302545449, "field S=11.1 (inv stronger)", 0.66970, 3209.0, 0.06),
    (244170332, "TOI-5530.01 (alias suspect)", 0.23723, 3209.0, 0.04),
]
QUIET_HOST = 2733409  # field control star used in validation injections


def _batman_model(t, P, t0, rp_rs, aR, b, u):
    return density.model(t, t0, P, rp_rs, aR, b, u)


def fit_candidate(tic, sector, P, t0_guess, dur_guess):
    cfg = settings.cfg()
    t, f, e, good, meta, dumps = search2.load_star(search2.find_lc(sector, tic))
    d = search2.prepare_usp(t[good], f[good], e[good], cfg)
    tf, ff, ef = d["flat"]
    # refine ephemeris on the full-prewhiten curve
    best = search2.usp_search(d, dumps, cfg)
    P, t0, dur = best["period"], best["t0"], best["duration"]
    depth = max(best["depth"], 1e-5)
    u = stellar.quad_ld(meta.get("teff"), meta.get("logg"))
    # window: within 3 durations of a transit centre, folded
    ph = ((tf - t0 + 0.5 * P) % P) - 0.5 * P
    win = np.abs(ph) < 3 * dur
    tw, fw, ew = tf[win], ff[win], ef[win]
    rstar = meta.get("radius") or np.nan
    # --- batman grid over (b, aR); rp from depth
    best_fit = (np.inf, None)
    for b in (0.0, 0.3, 0.6, 0.85):
        for aR in (3, 5, 8, 12, 20):
            try:
                mod = _batman_model(tw, P, t0, np.sqrt(depth), aR, b, u)
            except Exception:
                continue
            chi2 = float(np.sum(((fw - mod) / ew) ** 2))
            if chi2 < best_fit[0]:
                best_fit = (chi2, dict(b=b, aR=aR, rp_rs=float(np.sqrt(depth))))
    chi2_tr, fit = best_fit
    # --- sine at P (1 harmonic + offset) on same window points (unfolded time base)
    X = np.column_stack([np.ones_like(tw), np.sin(2 * np.pi * (tw - t0) / P), np.cos(2 * np.pi * (tw - t0) / P)])
    coef, *_ = np.linalg.lstsq(X / ew[:, None], fw / ew, rcond=None)
    chi2_sine = float(np.sum(((fw - X @ coef) / ew) ** 2))
    # --- EB at 2P: two boxes (primary depth d1 at t0, secondary d2 at t0+P) on 2P fold
    ph2 = ((tw - t0 + P) % (2 * P)) - P  # phase in [-P, P) around primary at 0
    c1 = np.abs(ph2) < dur / 2
    c2 = np.abs(np.abs(ph2) - P) < dur / 2
    d1 = float(np.median(fw[~c1 & ~c2]) - np.median(fw[c1])) if c1.any() else np.nan
    d2 = float(np.median(fw[~c1 & ~c2]) - np.median(fw[c2])) if c2.any() else np.nan
    mod_eb = np.ones_like(fw)
    mod_eb[c1] -= d1 if np.isfinite(d1) else 0
    mod_eb[c2] -= d2 if np.isfinite(d2) else 0
    chi2_eb = float(np.sum(((fw - mod_eb) / ew) ** 2))
    # odd/even at P
    st = BoxLeastSquares(tf, ff, dy=ef).compute_stats(P, dur, t0)
    rp_earth = float(np.sqrt(depth) * rstar * 109.076) if np.isfinite(rstar) else np.nan
    return dict(tic=tic, sector=sector, period=P, t0=t0, duration=dur, depth=depth, S=best["S"],
                chi2_transit=chi2_tr, chi2_sine=chi2_sine, chi2_eb2p=chi2_eb, n_win=int(win.sum()),
                fit_b=fit["b"] if fit else None, fit_aR=fit["aR"] if fit else None,
                rp_earth=rp_earth, rstar=rstar,
                depth_odd=float(st["depth_odd"][0]), depth_even=float(st["depth_even"][0]),
                eb_primary_depth=d1, eb_secondary_depth=d2,
                verdict=("transit" if chi2_tr <= min(chi2_sine, chi2_eb) else
                         ("sine/variable" if chi2_sine < chi2_eb else "EB@2P")))


def forward_simulate(fit, tic_host=QUIET_HOST, sector=70):
    """Inject the fitted transit model into a quiet host; run USP branch; report recovery."""
    if fit["fit_aR"] is None:
        return dict(recovered=False, note="no transit fit")
    cfg = settings.cfg()
    t, f, e, good, meta, dumps = search2.load_star(search2.find_lc(sector, tic_host))
    tg, fg, eg = t[good], f[good], e[good]
    u = stellar.quad_ld(meta.get("teff"), meta.get("logg"))
    t0i = float(tg.min() + 0.37 * fit["period"])
    mod = _batman_model(tg, fit["period"], t0i, np.sqrt(max(fit["depth"], 1e-6)),
                        fit["fit_aR"], fit["fit_b"], u)
    # reuse analyse pipeline by monkeypatching injection as a box approx is not
    # batman; instead run usp branch directly on injected arrays:
    d = search2.prepare_usp(tg, fg * mod, eg, cfg)
    r = search2.usp_search(d, dumps, cfg)
    rec = abs(r["period"] / fit["period"] - 1.0) < 0.01
    return dict(recovered=bool(rec), found_period=r["period"], found_S=r["S"], host_tic=tic_host)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sector", type=int, default=70)
    ap.add_argument("--out", default="/tmp/opencode/v13/simulations.csv")
    ap.add_argument("--no-forward", action="store_true")
    a = ap.parse_args()
    rows = []
    for tic, label, P, t0g, durg in CANDIDATES:
        fit = fit_candidate(tic, a.sector, P, t0g, durg)
        fit["label"] = label
        print(f"{label} tic={tic}: P={fit['period']:.5f} S={fit['S']:.1f} Rp={fit['rp_earth']:.2f}Re "
              f"chi2 transit/sine/EB2P={fit['chi2_transit']:.0f}/{fit['chi2_sine']:.0f}/{fit['chi2_eb2p']:.0f} "
              f"odd/even={fit['depth_odd']*1e6:.0f}/{fit['depth_even']*1e6:.0f}ppm -> {fit['verdict']}", flush=True)
        if not a.no_forward:
            fw = forward_simulate(fit)
            fit.update({f"fwd_{k}": v for k, v in fw.items()})
            print(f"   forward-sim into TIC {QUIET_HOST}: recovered={fw.get('recovered')} "
                  f"P={fw.get('found_period')} S={fw.get('found_S')}", flush=True)
        rows.append(fit)
    pd.DataFrame(rows).to_csv(a.out, index=False)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
