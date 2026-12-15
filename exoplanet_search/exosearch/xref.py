"""Unified batch cross-referencing of candidate rows against external catalogues.

Supersedes the single-star `catalogs.crossmatch` for table work (that helper is
kept for the v1.0 task path). Core functions are pure DataFrame-in/DataFrame-out
(no network, no file I/O) so they are unit-testable and safe to use beside the
registered v1.1/v1.2 search path, which they do not modify.

A candidate row needs `tic` and `period`; `t0`, `P_grid_halfwidth` and `toi`/
`key` are used when present. Each catalogue frame needs `tic` and `period`
plus an id column (`id`, or the first of toi/ctoi/pl_name/TIC/name if present)
and optionally `t0`, `disp`.

Matching rules
--------------
* Same TIC required (catalogue identity is by TIC, as everywhere in Astrolab).
* Period match: best harmonic k in (1, 2, 1/2, 3, 1/3) minimising
  |P_cand * k / P_cat - 1|. A match needs that minimum < tol, where tol is
  `rel_tol` (default 0.01) widened, when the candidate carries a plateau
  halfwidth, to the plateau tolerance used by known_planets (up to 3 halfwidths
  in period units — see `effective_tol`).
* Epoch match (only when both sides have t0): phase difference of the two
  epochs modulo the catalogue period < `epoch_tol_frac` of the period
  (default 0.1). Reported, never required: catalogue epochs use different
  conventions, so epoch mismatch downgrades confidence, it does not erase a
  same-TIC period match.
* `match` per catalogue: "none" | "tic_only" | "period" | "period+epoch".
  Harmonic != 1 with a period match is reported as `period_harmonic:<k>`.

Internal cross-referencing (`internal_pairs`) is catalogue-free: same-TIC
rows in different sectors with consistent period/epoch are multi-sector
confirmations; different-TIC rows with consistent period *and* epoch are
blend/systematics suspects (one real ephemeris seen in two apertures, or a
spacecraft common mode).
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

HARMONICS = (1.0, 2.0, 0.5, 3.0, 1.0 / 3.0, 4.0, 0.25, 5.0, 0.2, 6.0, 1.0 / 6.0)  # incl. P/5 aliases (USP-grid folds of 3-5 d signals)
_ID_CANDIDATES = ("id", "toi", "ctoi", "pl_name", "TIC", "name", "pl_letter")


# ----------------------------------------------------------------- provenance
def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def catalogue_provenance(paths) -> dict:
    """{name: {sha256, rows, bytes}} for local catalogue files (provenance record)."""
    out = {}
    for p in paths:
        p = Path(p)
        if not p.exists():
            out[p.name] = {"present": False}
            continue
        rows = None
        if p.suffix == ".csv":
            try:
                rows = int(sum(1 for _ in open(p, encoding="utf-8", errors="ignore")) - 1)
            except OSError:
                rows = None
        out[p.name] = {"present": True, "sha256": sha256_file(p), "rows": rows, "bytes": p.stat().st_size}
    return out


# ------------------------------------------------------------------- matching
def effective_tol(period, halfwidth, rel_tol=0.01, plateau_k=3.0):
    """Relative period tolerance, widened by the BLS plateau halfwidth when available."""
    tol = float(rel_tol)
    if halfwidth is not None and np.isfinite(halfwidth) and period and np.isfinite(period) and period > 0:
        tol = max(tol, float(plateau_k) * float(halfwidth) / float(period))
    return tol


def best_period_match(period, ref_periods, halfwidth=None, rel_tol=0.01):
    """-> (matched, harmonic, rel_diff) choosing the harmonic closest to 1 in log-ratio."""
    refs = np.asarray([r for r in np.asarray(ref_periods, float) if np.isfinite(r) and r > 0], float)
    if not len(refs) or not period or not np.isfinite(period) or period <= 0:
        return False, None, np.nan
    tol = effective_tol(period, halfwidth, rel_tol)
    best = (np.inf, None)
    for k in HARMONICS:
        d = np.abs(period * k / refs - 1.0)
        j = int(np.argmin(d))
        if d[j] < best[0]:
            best = (float(d[j]), k)
    return bool(best[0] < tol), best[1], best[0]


def _epoch_phase_diff(t0_a, t0_b, period):
    """Absolute phase difference in [0, 0.5] between two epochs at the given period."""
    if t0_a is None or t0_b is None or not period or not np.isfinite(period) or period <= 0:
        return np.nan
    if not (np.isfinite(t0_a) and np.isfinite(t0_b)):
        return np.nan
    ph = abs((float(t0_a) - float(t0_b)) / float(period)) % 1.0
    return float(min(ph, 1.0 - ph))


def _id_values(frame):
    for c in _ID_CANDIDATES:
        if c in frame.columns:
            return frame[c].astype(str)
    return frame.index.astype(str)


def _match_one_catalogue(cand, cat, name, rel_tol=0.01, epoch_tol_frac=0.10):
    """Per-candidate match record for one catalogue frame (same-TIC rows only)."""
    if cat is None or len(cat) == 0 or "tic" not in cat.columns:
        return dict(match="none", ids=None, cat_period=np.nan, harmonic=np.nan,
                    rel_diff=np.nan, epoch_phase=np.nan, disp=None)
    tic = int(cand["tic"])
    same = cat[pd.to_numeric(cat["tic"], errors="coerce") == tic]
    if len(same) == 0:
        return dict(match="none", ids=None, cat_period=np.nan, harmonic=np.nan,
                    rel_diff=np.nan, epoch_phase=np.nan, disp=None)
    periods = pd.to_numeric(same["period"], errors="coerce").to_numpy(float) if "period" in same else np.array([])
    hw = cand.get("P_grid_halfwidth") if hasattr(cand, "get") else None
    matched, harm, rel_diff = best_period_match(cand.get("period"), periods, hw, rel_tol)
    ids = ";".join(dict.fromkeys(_id_values(same).tolist()))
    disp = None
    if "disp" in same.columns:
        disp = ";".join(dict.fromkeys(same["disp"].fillna("").astype(str).tolist())) or None
    if not matched:
        finite = periods[np.isfinite(periods)]
        return dict(match="tic_only", ids=ids, cat_period=float(finite[0]) if len(finite) else np.nan,
                    harmonic=np.nan, rel_diff=float(rel_diff) if np.isfinite(rel_diff) else np.nan,
                    epoch_phase=np.nan, disp=disp)
    # period matched: report the catalogue row closest under the winning harmonic
    k = harm
    j = int(np.nanargmin(np.abs(float(cand["period"]) * k / periods - 1.0)))
    row = same.iloc[j]
    eph = np.nan
    if "t0" in same.columns and hasattr(cand, "get") and cand.get("t0") is not None:
        eph = _epoch_phase_diff(cand.get("t0"), row.get("t0"), row.get("period"))
    kind = "period+epoch" if (np.isfinite(eph) and eph < epoch_tol_frac) else "period"
    if k != 1.0:
        kind = f"{kind}_harmonic:{k:g}"
    return dict(match=kind, ids=ids, cat_period=float(row["period"]), harmonic=float(k),
                rel_diff=float(rel_diff), epoch_phase=float(eph) if np.isfinite(eph) else np.nan, disp=disp)


def cross_reference(candidates, catalogues, rel_tol=0.01, epoch_tol_frac=0.10):
    """Cross-reference a candidate table against {name: catalogue frame}.

    Returns one row per candidate with, per catalogue `<name>_match`,
    `<name>_ids`, `<name>_period`, `<name>_harmonic`, `<name>_rel_diff`,
    `<name>_epoch_phase`, `<name>_disp`, plus `n_period_matches` and
    `any_period_match` summary columns. Input columns are preserved.
    """
    cand = candidates.copy()
    out = cand.copy()
    n_match = np.zeros(len(cand), dtype=int)
    for name, cat in catalogues.items():
        recs = [_match_one_catalogue(row, cat, name, rel_tol, epoch_tol_frac) for _, row in cand.iterrows()]
        out[f"{name}_match"] = [r["match"] for r in recs]
        out[f"{name}_ids"] = [r["ids"] for r in recs]
        out[f"{name}_period"] = [r["cat_period"] for r in recs]
        out[f"{name}_harmonic"] = [r["harmonic"] for r in recs]
        out[f"{name}_rel_diff"] = [r["rel_diff"] for r in recs]
        out[f"{name}_epoch_phase"] = [r["epoch_phase"] for r in recs]
        out[f"{name}_disp"] = [r["disp"] for r in recs]
        n_match += np.array([str(r["match"]).startswith("period") for r in recs], dtype=int)
    out["n_period_matches"] = n_match
    out["any_period_match"] = n_match > 0
    return out


def summarize(xref, catalogue_names):
    """Counts per catalogue and match kind, as a JSON-safe dict."""
    s = {"n_candidates": int(len(xref)), "by_catalogue": {}, "n_any_period_match": int(xref["any_period_match"].sum()) if len(xref) else 0}
    for name in catalogue_names:
        col = f"{name}_match"
        if col not in xref.columns:
            continue
        kinds = {}
        for m, n in xref[col].value_counts(dropna=False).items():
            kinds[str(m)] = int(n)
        s["by_catalogue"][name] = kinds
    return s


# ------------------------------------------------------- internal (same survey)
def internal_pairs(df, rel_tol=0.01, epoch_tol_frac=0.10):
    """Pairs of candidate rows worth a human look, from the survey's own table.

    Kinds: `multi_sector_same_tic` (same TIC, different sector, period match),
    `cross_tic_same_ephemeris` (different TIC, period + epoch match: blend or
    common-mode systematics suspect). Needs tic, period, and (for the second
    kind) t0; sector defaults to a single value when absent.
    """
    rows = []
    if df is None or len(df) < 2:
        return pd.DataFrame(columns=["kind", "tic_a", "tic_b", "sector_a", "sector_b", "period_a", "period_b", "harmonic", "epoch_phase"])
    d = df.copy()
    d["tic"] = pd.to_numeric(d["tic"], errors="coerce")
    d["period"] = pd.to_numeric(d["period"], errors="coerce")
    if "sector" not in d.columns:
        d["sector"] = 0
    idx = d.index.tolist()
    for ii in range(len(idx)):
        a = d.loc[idx[ii]]
        if not np.isfinite(a["period"]):
            continue
        for jj in range(ii + 1, len(idx)):
            b = d.loc[idx[jj]]
            if not np.isfinite(b["period"]):
                continue
            matched, harm, _ = best_period_match(a["period"], [b["period"]], rel_tol=rel_tol)
            if not matched:
                continue
            eph = _epoch_phase_diff(a.get("t0"), b.get("t0"), b["period"])
            if int(a["tic"]) == int(b["tic"]):
                if int(a["sector"]) == int(b["sector"]):
                    continue
                kind = "multi_sector_same_tic"
            else:
                if not (np.isfinite(eph) and eph < epoch_tol_frac):
                    continue
                kind = "cross_tic_same_ephemeris"
            rows.append(dict(kind=kind, tic_a=int(a["tic"]), tic_b=int(b["tic"]),
                             sector_a=int(a["sector"]), sector_b=int(b["sector"]),
                             period_a=float(a["period"]), period_b=float(b["period"]),
                             harmonic=float(harm), epoch_phase=float(eph) if np.isfinite(eph) else np.nan))
    return pd.DataFrame(rows, columns=["kind", "tic_a", "tic_b", "sector_a", "sector_b", "period_a", "period_b", "harmonic", "epoch_phase"])


# ------------------------------------------------------------------------ CLI
def load_local_catalogues():
    """Catalogue frames from the standard caches (may refresh over the network if stale)."""
    from . import catalogs
    cats = catalogs.load_catalogs()
    out = {"toi": cats["toi"], "ctoi": cats["ctoi"], "pscomppars": cats["ps"].rename(
        columns={"pl_name": "id", "pl_orbper": "period"}) if len(cats["ps"]) else cats["ps"]}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="Cross-reference candidates against TOI/CTOI/pscomppars (+ provenance).")
    ap.add_argument("candidates", help="CSV with at least tic,period (t0, P_grid_halfwidth, sector optional)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--summary", default=None)
    ap.add_argument("--rel-tol", type=float, default=0.01)
    a = ap.parse_args(argv)
    cand = pd.read_csv(a.candidates)
    cats = load_local_catalogues()
    xref = cross_reference(cand, cats, rel_tol=a.rel_tol)
    xref.to_csv(a.out, index=False)
    from . import config as _cfg
    prov = catalogue_provenance(sorted(_cfg.CATALOG_DIR.glob("*.csv")))
    summary = summarize(xref, list(cats))
    summary["provenance_files"] = prov
    print(json.dumps(summary, indent=1))
    if a.summary:
        Path(a.summary).write_text(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
