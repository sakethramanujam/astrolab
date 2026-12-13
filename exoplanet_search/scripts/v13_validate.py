"""v1.3 validation run: USP controls, inverted nulls, field controls, second-planet
controls, and injections (old registered grid vs new USP branch).

Writes CSVs + prints a summary table. Run:
  .venv/bin/python -m scripts.v13_validate --out-dir /tmp/v13out
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from exosearch.v13 import search2

USP_CONTROLS = [  # tic, toi, P_catalogue (from local ExoFOP table)
    (244161191, "278.01", 0.299), (258804746, "2431.01", 0.2242),
    (369480087, "4522.01", 0.3643), (380887434, "4527.01", 0.3994),
    (387423096, "4644.01", 0.3182), (257562160, "5320.01", 0.3852),
    (244170332, "5530.01", 0.4774), (301235044, "6835.01", 0.2803),
]
MULTI_CONTROLS = [
    (262715204, [7.139, 3.472, 10.453]), (407966340, [7.049, 3.044]),
    (415969908, [11.67, 7.201]), (91251292, [3.991, 13.078]),
    (270355392, [5.026, 10.739]), (303204165, [8.835, 11.07]),
    (318836983, [5.654, 2.393]),
]
FIELD_TICS = [2733409, 2733520, 2761023, 300000001]  # replaced below by real directory picks if missing


def period_match(p_found, p_cat, tol=0.01):
    if p_found is None or not np.isfinite(p_found) or p_cat <= 0:
        return False
    return abs(p_found / p_cat - 1.0) < tol


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sector", type=int, default=70)
    ap.add_argument("--out-dir", default="/tmp/opencode/v13")
    ap.add_argument("--skip-invert", action="store_true")
    a = ap.parse_args()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    sec, rows = a.sector, []

    def run(tic, mode, invert=False, inject=None, tag=""):
        path = search2.find_lc(sec, tic)
        rs = search2.analyse_file(path, mode=mode, invert=invert, inject=inject)
        for r in rs:
            r = {**r, "tic": tic, "sector": sec, "tag": tag}
            if inject:
                r.update({f"inj_{k}": v for k, v in inject.items()})
            rows.append(r)
            print(f"[{tag}] tic={tic} mode={mode} invert={invert} rank={r.get('rank')} P={r.get('period')} S={r.get('S')}", flush=True)
        return rs

    # 1) USP controls + inverted nulls
    for tic, toi, pcat in USP_CONTROLS:
        run(tic, "usp", tag=f"uspctl:{toi}")
        if not a.skip_invert:
            run(tic, "usp", invert=True, tag=f"uspctl-inv:{toi}")

    # 2) field controls: first 6 FITS in sector dir whose TIC has no USP TOI
    lc = sorted((Path(f"/media/nfs01/astro_data/tess/s{sec:04d}/lc")).glob("*.fits"))[:200]
    usp_tics = {t for t, _, _ in USP_CONTROLS}
    field = []
    for p in lc:
        tic = int(p.name.split("-")[-3].lstrip("0") or 0)
        if tic and tic not in usp_tics:
            field.append(tic)
        if len(field) == 6:
            break
    for tic in field:
        run(tic, "usp", tag="field")
        if not a.skip_invert:
            run(tic, "usp", invert=True, tag="field-inv")

    # 3) second-planet controls (iterative track)
    for tic, _ps in MULTI_CONTROLS:
        run(tic, "iter", tag="multi")
    for tic, _ps in MULTI_CONTROLS[:2]:
        if not a.skip_invert:
            run(tic, "iter", invert=True, tag="multi-inv")

    # 4) injections into field hosts: USP (P<0.5, invisible to registered grid) and P=0.8
    inj_cfgs = [dict(P=0.35, depth=0.0015, duration=0.04, t0_frac=0.37),
                dict(P=0.80, depth=0.0010, duration=0.06, t0_frac=0.41)]
    for tic in field[:3]:
        for k, inj in enumerate(inj_cfgs):
            run(tic, "usp", inject=inj, tag=f"inj{k}")
            run(tic, "usp", invert=False, inject=None, tag=f"inj{k}-control")  # same star, no injection

    df = pd.DataFrame(rows)
    df.to_csv(out / "v13_rows.csv", index=False)

    # --- summary
    print("\n=== SUMMARY ===")
    print(f"field control TICs: {field}")
    usp = df[(df.tag.str.startswith("uspctl:")) & (df["rank"] == 1)]
    for tic, toi, pcat in USP_CONTROLS:
        r = usp[usp.tic == tic]
        if len(r):
            r = r.iloc[0]
            print(f"USP {toi} tic={tic} Pcat={pcat} found={r.period:.4f} dS={abs(r.period/pcat-1)*100:.2f}% S={r.S:.1f} match={period_match(r.period, pcat)}")
    inv = df[df.tag.str.startswith("uspctl-inv")]
    print(f"inverted USP controls: max rank1 S = {inv[inv['rank']==1].S.max():.2f} (n={len(inv[inv['rank']==1])})")
    finv = df[df.tag == "field-inv"]
    print(f"inverted field controls: max rank1 S = {finv[finv['rank']==1].S.max() if len(finv) else float('nan')}")
    multi = df[df.tag == "multi"]
    for tic, ps in MULTI_CONTROLS:
        sub = multi[multi.tic == tic]
        found = [round(float(x), 3) for x in sub.period]
        hits = [any(period_match(x, pc, tol=0.02) for x in sub.period) for pc in ps]
        print(f"MULTI tic={tic} catalogue={ps} found={found} catalogue_hits={hits}")
    inj = df[df.tag.str.startswith("inj")]
    for (tic, q), g in inj.groupby([inj.tic, inj.tag.str[:4]]):
        pass
    for _, r in df[df.tag.isin(["inj0", "inj1"])].iterrows():
        ok = period_match(r.period, r.inj_P)
        print(f"INJ tic={r.tic} Ptrue={r.inj_P} found={r.period:.4f} S={r.S:.1f} match={ok}")
    (out / "summary.json").write_text(json.dumps(
        {"field_tics": field, "n_rows": int(len(df))}, indent=1))
    print(f"wrote {out/'v13_rows.csv'} ({len(df)} rows)")


if __name__ == "__main__":
    main()
