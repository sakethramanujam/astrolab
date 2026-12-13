"""Visualizations for the v1.3 validation + candidate simulations.

Writes PNGs to exoplanet_search/docs/figures/ :
  v13_folded_candidates.png   folded light curves (controls, EB suspect, sinusoid)
  v13_S_distributions.png     screen S distributions: field160 + inverted controls
  v13_usp_real_vs_inverted.png paired real/inverted S for the 8 USP controls
  v13_multi_recovery.png      catalogue vs found periods for multi systems
Run: python -m scripts.v13_plots [--sector 70]
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from exosearch import density, stellar
from exosearch.v13 import search2
from exosearch.v11 import settings

FIGDIR = Path(__file__).resolve().parents[1] / "docs" / "figures"


def folded_panel(ax, tic, sector, label, P=None, t0=None, dur=None):
    cfg = settings.cfg()
    t, f, e, good, meta, dumps = search2.load_star(search2.find_lc(sector, tic))
    d = search2.prepare_usp(t[good], f[good], e[good], cfg)
    best = search2.usp_search(d, dumps, cfg)
    P = P or best["period"]
    t0 = best["t0"] if t0 is None else t0
    dur = dur or best["duration"]
    tf, ff, ef = d["flat"]
    ph = ((tf - t0 + 0.5 * P) % P) - 0.5 * P
    win = np.abs(ph) < max(3 * dur, 0.15 * P)
    # binned profile
    edges = np.linspace(ph[win].min(), ph[win].max(), 41)
    xs, ys, es = [], [], []
    for i in range(len(edges) - 1):
        m = win & (ph >= edges[i]) & (ph < edges[i + 1])
        if m.sum() >= 3:
            xs.append(0.5 * (edges[i] + edges[i + 1])); ys.append(np.median(ff[m]) - 1)
            es.append(np.std(ff[m]) / np.sqrt(m.sum()))
    ax.errorbar(xs, ys, yerr=es, fmt=".", ms=4, color="#333333", ecolor="#999999", capsize=0)
    # box model overlay
    xx = np.linspace(min(xs), max(xs), 400)
    model_flux = np.where(np.abs(xx) < dur / 2, -best["depth"], 0.0)
    ax.plot(xx, model_flux, color="#c0392b", lw=1.6, label=f"box depth {-best['depth']*1e6:.0f} ppm")
    # batman best-ish overlay (b=0.3, aR from duration grid middle) for shape reference
    try:
        u = stellar.quad_ld(meta.get("teff"), meta.get("logg"))
        tt = t0 + xx
        k = np.sqrt(max(best["depth"], 1e-6))
        b_ill = 0.3
        aR_ill = float(np.clip(np.sqrt((1 + k) ** 2 - b_ill ** 2) * P / (np.pi * dur), 1.5, 100))
        bm = density.model(tt, t0, P, k, aR_ill, b_ill, u) - 1
        ax.plot(xx, bm, color="#2471a3", lw=1.4, ls="--", label=f"batman b=0.3 a/R*={aR_ill:.1f} (from duration)")
    except Exception:
        pass
    ax.set_title(f"{label}\nTIC {tic}  P={P:.5f} d  S={best['S']:.1f}", fontsize=10)
    ax.set_xlabel("phase offset (d)")
    ax.set_ylabel("rel. flux")
    ax.legend(fontsize=8, loc="lower left")
    ax.axhline(0, color="0.7", lw=0.8)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sector", type=int, default=70)
    ap.add_argument("--data-dir", default="/tmp/opencode/v13", help="validation run outputs")
    a = ap.parse_args()
    FIGDIR.mkdir(parents=True, exist_ok=True)
    print(f"figures -> {FIGDIR}")

    # 1) folded candidates
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    folded_panel(axes[0, 0], 258804746, a.sector, "TOI-2431 b (control, recovered)")
    folded_panel(axes[0, 1], 301235044, a.sector, "K2-141 / TOI-6835.01 (control)")
    folded_panel(axes[1, 0], 4619242, a.sector, "TIC 4619242 (EB suspect: odd/even 9287/1062 ppm)")
    folded_panel(axes[1, 1], 5796540, a.sector, "TIC 5796540 (sinusoid: sine model wins)")
    fig.suptitle("v1.3 USP branch — folded light curves (2-min, prewhitened, 0.3 d biweight)", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIGDIR / "v13_folded_candidates.png", dpi=150)
    plt.close(fig)
    print("v13_folded_candidates.png")

    # 2) S distributions
    field = pd.read_csv(Path(a.data_dir) / "field160_usp.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].hist(field.S.dropna(), bins=30, color="#2471a3", alpha=0.85)
    axes[0].axvline(5.7, color="k", ls="--", lw=1, label="uninjected/inverted field max (n=14)")
    axes[0].axvline(11, color="#c0392b", ls="--", lw=1, label="provisional USP threshold S~11")
    axes[0].set_xlabel("USP-branch rank-1 S"); axes[0].set_ylabel("stars (160 random S70)")
    axes[0].set_title("Field screen S distribution"); axes[0].legend(fontsize=8)
    # real vs inverted for USP controls + field top hits
    rows = pd.read_csv(Path(a.data_dir) / "v13_rows.csv")
    ctl = rows[(rows.tag.str.startswith("uspctl")) & (rows["rank"] == 1)]
    piv = ctl.pivot_table(index="tic", columns=ctl.tag.str.contains("inv"), values="S", aggfunc="first")
    x = np.arange(len(piv))
    axes[1].bar(x - 0.2, piv[False], width=0.4, label="real", color="#2471a3")
    axes[1].bar(x + 0.2, piv[True], width=0.4, label="inverted null", color="#c0392b")
    axes[1].set_xticks(x); axes[1].set_xticklabels([str(int(i))[-6:] for i in piv.index], rotation=45, fontsize=8)
    axes[1].set_xlabel("USP control TIC (last 6 digits)"); axes[1].set_ylabel("rank-1 S")
    axes[1].set_title("USP controls: real vs inverted S"); axes[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(FIGDIR / "v13_S_distributions.png", dpi=150); plt.close(fig)
    print("v13_S_distributions.png")

    # 3) multi recovery scatter
    multi = rows[(rows.tag == "multi")]
    cats = {262715204: [7.139, 3.472, 10.453], 407966340: [7.049, 3.044], 415969908: [11.67, 7.201],
            91251292: [3.991, 13.078], 270355392: [5.026, 10.739], 303204165: [8.835, 11.07],
            318836983: [5.654, 2.393]}
    fig, ax = plt.subplots(figsize=(7, 5))
    allp = [p for v in cats.values() for p in v]
    ax.plot([min(allp) * 0.8, max(allp) * 1.25], [min(allp) * 0.8, max(allp) * 1.25], "k--", lw=1, label="1:1")
    for tic, ps in cats.items():
        found = multi[multi.tic == tic].period.tolist()
        for pc in ps:
            hits = [f for f in found if abs(f / pc - 1) < 0.02 or abs(f * 2 / pc - 1) < 0.02 or abs(f / (pc * 2) - 1) < 0.02]
            if hits:
                ax.scatter(pc, hits[0], s=70, color="#2471a3", edgecolor="k", zorder=3)
            else:
                ax.scatter(pc, pc, s=90, marker="x", color="#c0392b", label="missed" if pc == ps[0] else None, zorder=3)
        for f in found:
            if not any(abs(f / pc - 1) < 0.02 or abs(f * 2 / pc - 1) < 0.02 for pc in ps):
                ax.scatter(f, f, s=40, marker="s", color="0.5", label="extra (noise/alias)" if f == found[0] else None)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("catalogue period (d)"); ax.set_ylabel("found period (d)")
    ax.set_title("Iterative search: catalogue vs found periods\n(blue = recovered, red x = missed, grey square = extra)")
    ax.legend(fontsize=8); fig.tight_layout()
    fig.savefig(FIGDIR / "v13_multi_recovery.png", dpi=150); plt.close(fig)
    print("v13_multi_recovery.png")


if __name__ == "__main__":
    main()
