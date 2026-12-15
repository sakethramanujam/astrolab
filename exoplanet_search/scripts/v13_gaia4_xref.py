"""Gaia DR4 cross-referencing for Astrolab v1.3 candidates and screen hits.

Downloads (cached) gaiadr4.vari_planetary_transit (1,007 events) and
gaiadr4.gaia_exoplanet_candidates (9,595) via TAP, then:
  1. priority TICs (vetted candidates) -> Gaia DR4 source_id by 2" cone on
     gaiadr4.gaia_source -> membership in the Gaia candidate/transit tables,
     with period comparison;
  2. reverse: all Gaia transit systems -> TIC (position match to the local
     TIC82 subset) -> check our pooled sector screens for the same TIC/period.

  python -m scripts.v13_gaia4_xref --out /tmp/opencode/gaia4/xref.csv
"""
from __future__ import annotations

import argparse
import io
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

from exosearch import stellar

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
CACHE = Path("/tmp/opencode/gaia4")


def tap(q, timeout=600):
    r = requests.post(TAP, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=timeout)
    if r.status_code != 200:
        raise RuntimeError(f"TAP {r.status_code}: {r.text[:400]}")
    return pd.read_csv(io.BytesIO(r.content), low_memory=False)


def download_tables():
    CACHE.mkdir(parents=True, exist_ok=True)
    vt_p, gn_p = CACHE / "vari_planetary_transit.csv", CACHE / "gaia_exoplanet_candidates.csv"
    if not vt_p.exists():
        tap("SELECT TOP 10000 * FROM gaiadr4.vari_planetary_transit").to_csv(vt_p, index=False)
    if not gn_p.exists():
        tap("SELECT TOP 100000 * FROM gaiadr4.gaia_exoplanet_candidates").to_csv(gn_p, index=False)
    return pd.read_csv(vt_p), pd.read_csv(gn_p)


def gaia_source_ids_for_tics(tics):
    """TIC -> gaiadr4 source_id via 2 arcsec cone (ra/dec from TIC params)."""
    tp = stellar.tic_params(list(tics), log=lambda *a: None)
    out = {}
    for tic in tics:
        tic = int(tic)
        if tic not in tp.index:
            out[tic] = dict(found=False, note="not in TIC params")
            continue
        ra, dec = float(tp.loc[tic].ra), float(tp.loc[tic].dec)
        q = (f"SELECT TOP 1 source_id, ra, dec FROM gaiadr4.gaia_source "
             f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.000556)) = 1")
        try:
            r = tap(q, timeout=120)
            if len(r):
                out[tic] = dict(found=True, source_id=int(r.source_id.iloc[0]), ra=float(r.ra.iloc[0]), dec=float(r.dec.iloc[0]))
            else:
                out[tic] = dict(found=False, note="no Gaia DR4 source within 2 arcsec")
        except Exception as e:  # noqa: BLE001
            out[tic] = dict(found=False, note=f"TAP err {type(e).__name__}")
    return out


def gaia_positions_for_source_ids(ids):
    rows = []
    ids = [int(x) for x in ids]
    for i in range(0, len(ids), 200):
        chunk = ids[i:i + 200]
        q = f"SELECT source_id, ra, dec FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(map(str, chunk))})"
        rows.append(tap(q))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=["source_id", "ra", "dec"])


def period_verdict(p_ours, p_gaia):
    if not (np.isfinite(p_ours) and np.isfinite(p_gaia)) or p_gaia <= 0:
        return "no-gaia-period"
    for k, lab in [(1, "exact"), (2, "harmonic:2"), (0.5, "harmonic:0.5"), (3, "harmonic:3"), (1 / 3, "harmonic:1/3")]:
        if abs(p_ours * k / p_gaia - 1) < 0.02:
            return lab
    return "period-mismatch"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="/tmp/opencode/gaia4/xref.csv")
    ap.add_argument("--priority-csv", default="/tmp/opencode/v13/allsectors_centroid_pass.csv")
    ap.add_argument("--s70-extra", default="/tmp/opencode/v13/sector70_deepvet.csv")
    a = ap.parse_args()
    vt, gn = download_tables()
    print(f"Gaia DR4: {len(vt)} transit events, {len(gn)} candidates")
    vt_by_source = {int(s): g for s, g in vt.groupby("source_id")}
    gn_by_source = {int(s): g for s, g in gn.groupby("source_id")}

    # ---- 1) priority candidates -> Gaia
    prio = pd.read_csv(a.priority_csv)
    cand = {}
    for r in prio.itertuples():
        cand[int(r.tic)] = float(r.period_full)
    try:
        s70 = pd.read_csv(a.s70_extra)
        for r in s70.itertuples():
            cand.setdefault(int(r.tic), float(r.period))
    except Exception:
        pass
    print(f"priority TICs: {len(cand)}")
    idmap = gaia_source_ids_for_tics(sorted(cand))
    rows = []
    for tic, p_ours in sorted(cand.items()):
        m = idmap.get(tic, {})
        row = dict(tic=tic, period_ours=p_ours, gaia_found=m.get("found", False), gaia_note=m.get("note", ""))
        if m.get("found"):
            sid = int(m["source_id"])
            row["gaia_source_id"] = sid
            row["in_gaia_candidates"] = sid in gn_by_source
            if row["in_gaia_candidates"]:
                g = gn_by_source[sid].iloc[0]
                row["gaia_candidate_id"] = g.get("gaia_candidate_id")
                row["gaia_origin"] = g.get("origin")
                row["gaia_solution_type"] = g.get("solution_type")
            row["in_gaia_transits"] = sid in vt_by_source
            if row["in_gaia_transits"]:
                g = vt_by_source[sid].iloc[0]
                row["gaia_transit_period"] = float(g.transit_period)
                row["gaia_transit_depth"] = float(g.transit_depth)
                row["period_verdict"] = period_verdict(p_ours, float(g.transit_period))
        rows.append(row)
    prio_df = pd.DataFrame(rows)
    prio_df.to_csv(a.out, index=False)
    print("\n== priority TICs in Gaia DR4 candidates ==")
    sub = prio_df[prio_df.in_gaia_candidates == True]  # noqa: E712
    print(sub.to_string(index=False) if len(sub) else "(none)")
    print("\n== priority TICs in Gaia DR4 transit table ==")
    sub2 = prio_df[prio_df.in_gaia_transits == True]  # noqa: E712
    print(sub2.to_string(index=False) if len(sub2) else "(none)")

    # ---- 2) reverse: Gaia transit systems -> TIC -> our screens
    pos = gaia_positions_for_source_ids(sorted(vt_by_source))
    tic82 = pd.read_parquet("/media/nfs01/astro_data/tess/catalogs/tic82_params.parquet", columns=["ID", "ra", "dec"])
    tic82 = tic82.dropna(subset=["ra", "dec"]).drop_duplicates("ID")
    tree = cKDTree(np.column_stack([tic82.ra.values, tic82.dec.values]))
    # crude cos(dec) scaling for arcsec distances
    dec_rad = np.radians(tic82.dec.values)
    # build scaled tree in degrees with cos factor applied per-point approx via unit vectors
    def uv(ra, dec):
        la, lo = np.radians(dec), np.radians(ra)
        return np.column_stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
    tree = cKDTree(uv(tic82.ra.values, tic82.dec.values))
    dist, idx = tree.query(uv(pos.ra.values, pos.dec.values), k=1)
    sep_arcsec = np.degrees(2 * np.arcsin(np.clip(dist / 2, 0, 1))) * 3600
    pos = pos.assign(tic=tic82.ID.values[idx], sep_arcsec=sep_arcsec)
    pos = pos[pos.sep_arcsec < 2.0]
    print(f"\nGaia transit systems position-matched to TIC82 subset (<2 arcsec): {len(pos)} of {1007}")
    scr = pd.read_csv("/tmp/opencode/v13/allsectors_s8_xref.csv") if Path("/tmp/opencode/v13/allsectors_s8_xref.csv").exists() else pd.DataFrame()
    hits = []
    vt_i = vt.set_index("source_id")
    for r in pos.itertuples():
        sid = int(r.source_id)
        if sid not in vt_i.index:
            continue
        gp = float(vt_i.loc[sid].transit_period) if not isinstance(vt_i.loc[sid], pd.DataFrame) else float(vt_i.loc[sid].transit_period.iloc[0])
        if len(scr):
            g = scr[scr.tic == int(r.tic)]
            for srow in g.itertuples():
                v = period_verdict(float(srow.period), gp)
                if v != "period-mismatch":
                    hits.append(dict(tic=int(r.tic), gaia_source_id=sid, gaia_period=gp, our_period=float(srow.period),
                                     our_sector=int(srow.sector), our_S=float(srow.S), verdict=v))
    print(f"reverse hits (Gaia transit period matches our screen): {len(hits)}")
    for h in hits:
        print(h)
    hits_df = pd.DataFrame(hits)
    hits_df.to_csv(str(a.out).replace(".csv", "_reverse.csv"), index=False)
    print(f"wrote {a.out} and reverse file")


if __name__ == "__main__":
    main()
