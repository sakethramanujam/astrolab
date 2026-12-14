"""Multi-sector confirmation for surviving v1.3 candidates.

For each TIC: find SPOC 2-min light curves in OTHER sectors via lightkurve
(MAST), download, and measure the forced exact-box depth at the S70 ephemeris.
A candidate confirmed at consistent depth in >=1 other sector is upgraded;
absence everywhere else (star only ever observed in S70) is recorded, not held
against it. Also runs the Gaia-neighbour dilution test (deepvet.gaia_test).

  python -m scripts.v13_multisector --in deepvet.csv --out multisector.csv
"""
from __future__ import annotations

import argparse
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares

from exosearch import bls as bls10, deepvet
from exosearch.v13 import search2
from exosearch.v11 import settings

OUTDIR = Path("/tmp/opencode/v13/lc_other")


def forced_on_arrays(t, f, e, good, P, t0, dur):
    cfg = settings.cfg()
    d = search2.prepare_usp(t[good], f[good], e[good], cfg, prewhiten_on=True)
    tb, fb, eb = d["binned"]
    tf, ff, ef = d["flat"]
    st = BoxLeastSquares(tb, fb, dy=eb).compute_stats(P, dur, t0)
    _, _, prof = bls10.noise_profile(tf, ff, [dur])
    cd = prof[float(dur)][0]
    bin_d = float(np.median(np.diff(tb))) if len(tb) > 1 else 0.0014
    from exosearch.v11 import search as s11
    ntr = s11.exact_box(tb, fb, eb, P, t0, dur, None)["n_tr"]
    s = float(st["depth"][0]) * np.sqrt(max(ntr, 0)) / cd if cd and np.isfinite(cd) else np.nan
    return float(st["depth"][0]), float(st["depth"][1]), float(s), int(np.sum(np.asarray(st["per_transit_count"]) > 0))


def vet_one(row):
    tic, P, t0, dur = int(row["tic"]), float(row["period"]), float(row["t0"]), float(row["duration"])
    out = dict(tic=tic, period=P)
    # Gaia neighbours
    try:
        t70, _, _, _, meta70, _ = search2.load_star(search2.find_lc(70, tic))
        g = deepvet.gaia_test(meta70.get("ra"), meta70.get("dec"), meta70.get("tmag"), float(row.get("depth_full", np.nan)))
        out["gaia"] = str(g)[:300]
    except Exception as e:  # noqa: BLE001
        out["gaia"] = f"unavailable: {type(e).__name__}: {e}"[:200]
    # other-sector LCs via lightkurve
    res = []
    try:
        import lightkurve as lk
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            coll = lk.search_lightcurve(f"TIC {tic}", mission="TESS", author="SPOC", exptime=120)
        secs = sorted({int(s) for s in coll.table["sequence_number"]} - {70}) if len(coll) else []
        out["other_sectors_available"] = ",".join(map(str, secs))
        OUTDIR.mkdir(parents=True, exist_ok=True)
        for sec in secs[:6]:  # cap downloads
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    lc = coll[coll.table["sequence_number"] == sec].download(download_dir=str(OUTDIR))
                t = np.asarray(lc.time.value, float)
                fl = np.asarray(lc.flux.value, float)
                er = np.asarray(lc.flux_err.value, float)
                q = np.asarray(lc.quality.value, int) if hasattr(lc, "quality") else np.zeros(len(t), int)
                from exosearch import lightcurve
                good = lightcurve.good_mask(fl, er, q)
                med = np.nanmedian(fl[good])
                dep, derr, sfix, ntr = forced_on_arrays(t, fl / med, er / med, good, P, t0, dur)
                res.append(dict(sector=sec, depth_ppm=dep * 1e6, err_ppm=derr * 1e6, S=sfix, n_tr=ntr))
            except Exception as e:  # noqa: BLE001
                res.append(dict(sector=sec, error=f"{type(e).__name__}: {e}"[:120]))
    except Exception as e:  # noqa: BLE001
        out["other_sectors_available"] = f"search failed: {type(e).__name__}: {e}"[:200]
    det = [r for r in res if r.get("depth_ppm") is not None and r["err_ppm"] and abs(r["depth_ppm"] / r["err_ppm"]) > 3]
    out["n_other_detected"] = len(det)
    out["other_detail"] = "; ".join(
        f"S{r['sector']}:{r['depth_ppm']:.0f}+/-{r['err_ppm']:.0f}ppm(S={r['S']:.1f})" if "depth_ppm" in r else f"S{r['sector']}:err"
        for r in res)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    df = pd.read_csv(a.inp)
    # only candidates without a hard centroid failure (offset>0.5px & >3sigma) or peak-dist>1.5px
    def centroid_pass(s):
        d = eval(s) if isinstance(s, str) and s.startswith("{") else {}
        return not ((d.get("centroid_offset_px", 0) > 0.5 and d.get("centroid_offset_sigma", 0) > 3)
                    or d.get("diff_peak_dist_px", 0) > 1.5)
    keep = df[df.centroid.apply(centroid_pass)]
    print(f"deep-vet pass subset: {len(keep)} of {len(df)}")
    with Pool(a.workers) as pool:
        rows = pool.map(vet_one, keep.to_dict("records"))
    pd.DataFrame(rows).to_csv(a.out, index=False)
    for r in rows:
        print(f"TIC {r['tic']}: other sectors detected={r['n_other_detected']} :: {r['other_detail']}")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
