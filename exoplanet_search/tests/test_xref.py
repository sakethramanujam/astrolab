import numpy as np
import pandas as pd

from exosearch import xref


def _cats():
    toi = pd.DataFrame([
        dict(tic=1, id="TOI-1.01", period=10.0, t0=100.0, disp="PC"),
        dict(tic=2, id="TOI-2.01", period=3.0, t0=100.0, disp="FP"),
        dict(tic=3, id="TOI-3.01", period=7.5, t0=100.0, disp="PC"),
    ])
    ps = pd.DataFrame([
        dict(tic=1, id="Kepler-1 b", period=5.0),   # candidate at 10 d -> harmonic 2
        dict(tic=4, id="HD 4 b", period=20.0),
    ])
    return {"toi": toi, "ps": ps}


def test_period_and_tic_only():
    cand = pd.DataFrame([
        dict(tic=1, sector=59, period=10.001, t0=100.05, P_grid_halfwidth=np.nan),
        dict(tic=2, sector=59, period=9.0, t0=100.0, P_grid_halfwidth=np.nan),   # harmonic x3? 9*?/3: k=1/3 -> 1.0 exact
        dict(tic=3, sector=59, period=4.0, t0=100.0, P_grid_halfwidth=np.nan),   # same TIC, no period match
        dict(tic=99, sector=59, period=10.0, t0=100.0, P_grid_halfwidth=np.nan),  # unknown TIC
    ])
    out = xref.cross_reference(cand, _cats())
    assert out.loc[0, "toi_match"].startswith("period")
    assert out.loc[1, "toi_match"].startswith("period") and out.loc[1, "toi_harmonic"] == 1 / 3
    assert out.loc[2, "toi_match"] == "tic_only"
    assert out.loc[3, "toi_match"] == "none"
    assert out.loc[0, "ps_match"].startswith("period_harmonic") or "harmonic" in out.loc[0, "ps_match"]
    assert out.loc[0, "any_period_match"] and out.loc[0, "n_period_matches"] == 2
    s = xref.summarize(out, ["toi", "ps"])
    assert s["n_candidates"] == 4 and s["n_any_period_match"] == 2


def test_plateau_widens_tolerance():
    cand = pd.DataFrame([dict(tic=1, sector=59, period=10.15, t0=100.0, P_grid_halfwidth=0.08)])
    out = xref.cross_reference(cand, {"toi": _cats()["toi"]}, rel_tol=0.01)
    # 1.5% off: outside rel_tol, inside 3*halfwidth/P = 2.4%
    assert out.loc[0, "toi_match"].startswith("period")


def test_epoch_phase():
    assert abs(xref._epoch_phase_diff(100.0, 110.0, 10.0)) < 1e-9
    assert abs(xref._epoch_phase_diff(100.0, 105.0, 10.0) - 0.5) < 1e-9
    assert np.isnan(xref._epoch_phase_diff(100.0, None, 10.0))


def test_internal_pairs():
    df = pd.DataFrame([
        dict(tic=1, sector=59, period=10.0, t0=100.0),
        dict(tic=1, sector=60, period=10.002, t0=110.01),
        dict(tic=2, sector=60, period=10.0, t0=100.0),
        dict(tic=3, sector=60, period=10.5, t0=100.0),
    ])
    pairs = xref.internal_pairs(df)
    kinds = set(pairs.kind)
    assert kinds == {"multi_sector_same_tic", "cross_tic_same_ephemeris"}
    assert len(pairs) == 3  # tic1 s59-s60 multi-sector; tic1(s59)-tic2 and tic1(s60)-tic2 cross-TIC


def test_best_period_match_no_refs():
    ok, harm, d = xref.best_period_match(5.0, [])
    assert not ok and harm is None and np.isnan(d)
    ok, harm, d = xref.best_period_match(np.nan, [5.0])
    assert not ok
