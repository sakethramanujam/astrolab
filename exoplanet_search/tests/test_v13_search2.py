import numpy as np

from exosearch.v13 import search2


def test_usp_grid_bounds_and_spacing():
    t = np.sort(np.random.default_rng(0).uniform(0, 27, 5000))
    g = search2.usp_period_grid(t)
    assert g.min() >= 0.18 and g.max() <= 1.0
    assert np.all(np.diff(g) > 0)
    # frequency spacing roughly uniform
    f = 1.0 / g
    assert np.ptp(np.diff(f)) < 1e-6


def test_mask_transits():
    t = np.arange(0, 30, 0.02)
    keep = search2.mask_transits(t, period=5.0, t0=1.0, duration=0.1, mult=1.5)
    # centres at 1,6,11,... masked window +-0.15 d
    assert not keep[np.argmin(np.abs(t - 6.0))]
    assert keep[np.argmin(np.abs(t - 3.0))]


def test_harmonic_of():
    assert search2.harmonic_of(3.5, [7.0]) == 2.0
    assert search2.harmonic_of(7.0, [3.5]) == 0.5
    assert search2.harmonic_of(4.2, [7.0]) is None


def test_inject_model():
    t = np.arange(0, 10, 0.1)
    m = search2.inject_model(t, P=2.0, depth=0.01, t0=1.0, duration=0.2)
    assert m.min() == 0.99 and m.max() == 1.0
    assert 10 <= int((m < 1).sum()) <= 11  # 5 transits x ~2 cadences (boundary cadence)
