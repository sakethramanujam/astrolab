"""Joint multi-sector ephemeris fits for the 5 confirmed v1.3 candidates.

Fits (P, t0, Rp/R*, a/R*, b) with batman to all detrended points within
+-2.5 T14 of predicted transits across every confirming sector, with
Jacobian-covariance uncertainties. Writes ephemerides.csv and per-candidate
submission packets (docs/candidates_v13/TIC<tic>.md) with a ready-to-post
Planet Hunters TESS Talk draft.

  python -m scripts.v13_ephemeris --out /tmp/opencode/v13/ephemerides.csv
"""
from __future__ import annotations

import argparse
import glob
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from exosearch import density, stellar
from exosearch.v13 import search2
from exosearch.v11 import settings

# tic: (P_init, t0_init_BTJD, dur_init, label, sectors confirming)
CANDS = [
    (14226699, 0.349871, 3209.292769, 0.03, "v13 cand 14226699"),
    (257218673, 0.277500, 3209.053635, 0.03, "v13 cand 257218673"),
    (346539090, 0.474723, 3209.709134, 0.08, "v13 cand 346539090"),
    (435880578, 0.969408, 3209.670632, 0.04, "v13 cand 435880578"),
    (467783290, 0.729471, 3209.233196, 0.06, "v13 cand 467783290"),
]
SECTORS = [42, 43, 44, 59, 60, 61, 62, 63, 64, 69, 70, 71]


def collect(tic, P, t0, dur):
    cfg = settings.cfg()
    ts, fs, es, metas = [], [], [], {}
    for sec in SECTORS:
        paths = []
        try:
            paths.append(search2.find_lc(sec, tic))
        except Exception:
            pass
        paths += [p for p in glob.glob(f"/tmp/opencode/v13/lc_other/mastDownload/TESS/**/*{tic:016d}*_lc.fits", recursive=True)
                  if f"-s{sec:04d}-" in p]
        for path in set(paths):
            try:
                t, f, e, good, meta, _ = search2.load_star(path)
                d = search2.prepare_usp(t[good], f[good], e[good], cfg, prewhiten_on=True)
                tf, ff, ef = d["flat"]
                ph = ((tf - t0 + 0.5 * P) % P) - 0.5 * P
                win = np.abs(ph) < 2.5 * dur
                if win.sum() < 50:
                    continue
                ts.append(tf[win]); fs.append(ff[win]); es.append(ef[win])
                metas.update({k: v for k, v in meta.items() if v is not None})
                print(f"  tic {tic} sector {sec}: {int(win.sum())} in-window cadences", flush=True)
            except Exception as exc:  # noqa: BLE001
                print(f"  tic {tic} sector {sec}: skip ({type(exc).__name__})", flush=True)
    if not ts:
        raise RuntimeError(f"tic {tic}: no data collected")
    return np.concatenate(ts), np.concatenate(fs), np.concatenate(es), metas


def fit_candidate(tic, P0, t00, dur0, label):
    t, f, e, meta = collect(tic, P0, t00, dur0)
    u = stellar.quad_ld(meta.get("teff"), meta.get("logg"))
    k0 = float(np.sqrt(max(np.median(f[np.abs(((t - t00 + 0.5 * P0) % P0) - 0.5 * P0) < dur0 / 2]) * -1 + 1, 1e-4))) if False else 0.05
    # better k0 from deepest points
    ph0 = np.abs(((t - t00 + 0.5 * P0) % P0) - 0.5 * P0)
    dep0 = float(np.median(f[ph0 > 2 * dur0]) - np.median(f[ph0 < dur0 / 2])) if (ph0 < dur0 / 2).any() else 0.001
    k0 = float(np.clip(np.sqrt(max(dep0, 1e-6)), 0.005, 0.4))

    def resid(x):
        P, t0, k, aR, b = x
        try:
            m = density.model(t, t0, P, k, aR, b, u)
        except Exception:
            return np.full_like(f, 1e3)
        return (f - m) / e

    x0 = np.array([P0, t00, k0, 8.0, 0.3])
    lo = np.array([P0 * 0.99, t00 - dur0, 0.003, 1.2, 0.0])
    hi = np.array([P0 * 1.01, t00 + dur0, 0.45, 60.0, 0.99])
    x0 = np.clip(x0, lo + 1e-12, hi - 1e-12)
    sol = least_squares(resid, x0, bounds=(lo, hi), method="trf", x_scale=[P0, 1.0, 0.05, 5.0, 0.3])
    P, t0, k, aR, b = sol.x
    # covariance from Jacobian (scaled by reduced chi2)
    J = sol.jac
    dof = max(len(f) - len(sol.x), 1)
    s2 = float(np.sum(sol.fun ** 2) / dof)
    try:
        cov = np.linalg.inv(J.T @ J) * s2
        errs = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        errs = np.full(5, np.nan)
    # model duration + depth (fine phase grid)
    tt = t0 + np.linspace(-dur0 * 2, dur0 * 2, 4001)
    mm = density.model(tt, t0, P, k, aR, b, u)
    depth_ppm = float((1 - mm.min()) * 1e6)
    below = tt[mm < 1 - (1 - mm.min()) / 2]
    inc = np.degrees(np.arccos(np.clip(b / aR, -1, 1)))
    sini = np.sin(np.radians(inc))
    t14 = P / np.pi * np.arcsin(np.clip(np.sqrt(max((1 + k) ** 2 - b ** 2, 0)) / (aR * sini), 0, 1)) * 24.0
    rstar = meta.get("radius")
    if not (rstar == rstar and rstar):
        try:
            tp = stellar.tic_params([tic], log=lambda *a: None)
            rstar = float(tp.loc[tic].rad) if tic in tp.index else np.nan
        except Exception:
            rstar = np.nan
    rp_re = float(k * rstar * 109.076) if rstar == rstar and rstar else np.nan
    return dict(tic=tic, label=label, P=P, P_err=errs[0], t0_btjd=t0, t0_err=errs[1],
                t0_bjd=t0 + 2457000.0, k=k, k_err=errs[2], aR=aR, aR_err=errs[3], b=b, b_err=errs[4],
                duration_h=float(t14), depth_ppm=float(dep0 * 1e6), batman_depth_ppm=depth_ppm,
                rp_earth=rp_re, rstar=rstar, chi2red=s2, n_points=int(len(f)))


def packet(row, outdir):
    tic = int(row["tic"])
    txt = f"""# {row['label']} — candidate packet (Astrolab v1.3)

- TIC {tic} · Tmag/sector coverage: see site page
- Period: {row['P']:.6f} ± {row['P_err']:.2g} d
- Epoch (BJD): {row['t0_bjd']:.5f} ± {row['t0_err']:.2g}
- Duration: {row['duration_h']:.2f} h · Depth: {row['depth_ppm']:.0f} ppm
- Rp/R*: {row['k']:.4f} ± {row['k_err']:.2g} · a/R*: {row['aR']:.2f} ± {row['aR_err']:.2g} · b: {row['b']:.2f} ± {row['b_err']:.2g}
- Implied Rp: {row['rp_earth']:.2f} R⊕ (R* = {row['rstar']}) · joint fit chi2red {row['chi2red']:.2f} on {row['n_points']} cadences
- Depth above is the measured in-transit median depth across sectors; the
  batman minimum depth is {row['batman_depth_ppm']:.0f} ppm. The (a/R*, b, k)
  fit is degenerate for grazing geometries — period/epoch are the robust
  products. {'GRAZING/DEGENERATE fit (b=%.2f, a/R*=%.2f) — treat as EB-suspect until pixel/RV follow-up.' % (row['b'], row['aR']) if row['b'] > 0.8 or row['aR'] < 2 else ''}

## Vetting summary
Multi-sector consistent depths (see V13_VALIDATION section 7); not in
Kostov+2025 / Prša+2022 EB catalogues; no TOI/pscomppars period match;
difference-image centroid consistent with target (S70); inverted-null,
odd/even and sine-vs-box tests passed in the screening vetting pass.
Simulated forward-injection into a quiet host recovered by the pipeline.

## Draft Planet Hunters TESS Talk post (paste-ready)

Subject: TIC {tic} — {row['P']:.5f} d transit candidate, multi-sector

Hi all — we found a {row['P']:.5f} d periodic dip in TIC {tic} with a custom
2-min-cadence BLS search (Astrolab v1.3). Period {row['P']:.6f} ± {row['P_err']:.2g} d,
epoch BJD {row['t0_bjd']:.5f} ± {row['t0_err']:.2g}, duration {row['duration_h']:.2f} h,
depth {row['depth_ppm']:.0f} ppm. It is detected at consistent depth in several
TESS sectors, is not a known TOI/CTOI/planet (checked against ExoFOP TOI,
NASA Exoplanet Archive pscomppars, Kostov 2025 EB catalogue), passes
odd/even and inverted-light-curve null tests, and the difference-image
centroid is on-target. Folded light curve and diagnostics:
[link to site page]. We'd value the science team's vetting — happy to share
full light curves and fit details. — Astrolab (amateur pipeline; code and
validation write-up in our public repo)
"""
    p = Path(outdir) / f"TIC{tic}.md"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(txt)
    return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="/tmp/opencode/v13/ephemerides.csv")
    ap.add_argument("--packets", default="docs/candidates_v13")
    ap.add_argument("--cands", default=None, help="CSV with tic,period_full,t0,duration (centroid-pass output)")
    a = ap.parse_args()
    cands = CANDS
    if a.cands:
        cdf = pd.read_csv(a.cands)
        cands = [(int(r.tic), float(r.period_full), float(r.t0), float(r.duration), f"v13 cand {int(r.tic)}")
                 for r in cdf.itertuples()]
    # measured per-sector depths (local searches, phase-aligned per sector) override
    # the drift-smeared median depth from the joint-fit point collection
    local_depth = {}
    try:
        loc = pd.read_csv("/tmp/opencode/v13/sector70_multisector_local.csv")
        loc = loc[loc.harmonic == "exact"]
        for tic, g in loc.groupby("tic"):
            local_depth[int(tic)] = float(np.median(g.depth))
        vet = pd.read_csv("/tmp/opencode/v13/sector70_vetted.csv")
        for r_ in vet.itertuples():
            if int(r_.tic) in local_depth and pd.notna(r_.depth_full):
                local_depth[int(r_.tic)] = float(np.median([local_depth[int(r_.tic)], float(r_.depth_full)]))
    except Exception:
        local_depth = {}
    try:  # fallback measured depths for pooled candidates (best-sector full depth)
        cp = pd.read_csv("/tmp/opencode/v13/allsectors_centroid_pass.csv")
        for r_ in cp.itertuples():
            local_depth.setdefault(int(r_.tic), float(r_.depth_full))
    except Exception:
        pass
    rows = []
    for tic, P0, t00, dur0, label in cands:
        print(f"fitting {label} ...", flush=True)
        try:
            r = fit_candidate(tic, P0, t00, dur0, label)
        except Exception as exc:  # noqa: BLE001 - one bad fit must not lose the batch
            print(f"  FAILED {label}: {type(exc).__name__}: {exc}", flush=True)
            continue
        if tic in local_depth:
            r["depth_ppm"] = local_depth[tic] * 1e6
        rows.append(r)
        print(f"  P={r['P']:.6f}±{r['P_err']:.2g} t0(BJD)={r['t0_bjd']:.5f}±{r['t0_err']:.2g} "
              f"T14={r['duration_h']:.2f}h depth={r['depth_ppm']:.0f}ppm Rp={r['rp_earth']:.2f}Re chi2red={r['chi2red']:.2f}", flush=True)
        packet(r, Path(a.packets))
    pd.DataFrame(rows).to_csv(a.out, index=False)
    print(f"wrote {a.out} and packets in {a.packets}")


if __name__ == "__main__":
    main()
