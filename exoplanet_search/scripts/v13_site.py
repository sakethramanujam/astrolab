"""Build the v1.3 browser results page into site/v13.html (+ site/data/v13_status.json).

  python -m scripts.v13_site            # uses /tmp/opencode/v13 run outputs
Self-contained page (no external assets beyond the three figure PNGs copied
into site/assets/). Privacy-guard safe: no hostnames, IPs or local paths.
Re-run to refresh sector-run progress.
"""
from __future__ import annotations

import argparse
import html
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

SITE = Path(__file__).resolve().parents[1] / "site"
FIGS = Path(__file__).resolve().parents[1] / "docs" / "figures"
DATA = Path("/tmp/opencode/v13")


def _table(df: pd.DataFrame, cols, fmt=None) -> str:
    fmt = fmt or {}
    head = "".join(f"<th>{html.escape(str(c))}</th>" for c in cols)
    body = []
    for _, r in df.iterrows():
        cells = []
        for c in cols:
            v = r.get(c)
            if pd.isna(v) if not isinstance(v, (list, str)) else False:
                cells.append("<td></td>")
            elif c in fmt:
                cells.append(f"<td>{fmt[c](v)}</td>")
            else:
                cells.append(f"<td>{html.escape(str(v))}</td>")
        body.append("<tr>" + "".join(cells) + "</tr>")
    return f"<table><thead><tr>{head}</tr></thead><tbody>{''.join(body)}</tbody></table>"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=str(DATA))
    ap.add_argument("--sector-total", type=int, default=12797)
    a = ap.parse_args()
    data = Path(a.data_dir)
    (SITE / "assets").mkdir(parents=True, exist_ok=True)
    (SITE / "data").mkdir(parents=True, exist_ok=True)
    for name in ("v13_folded_candidates.png", "v13_S_distributions.png", "v13_multi_recovery.png"):
        shutil.copy2(FIGS / name, SITE / "assets" / name)

    sims = pd.read_csv(data / "simulations.csv") if (data / "simulations.csv").exists() else pd.DataFrame()
    screen_path = data / "sector0070_usp_screen.csv"
    screen = pd.read_csv(screen_path) if screen_path.exists() else pd.DataFrame()
    n_done = int((screen["rank"] == 1).sum()) if len(screen) and "rank" in screen else 0
    top = (screen[screen["rank"] == 1].nlargest(15, "S")[["tic", "period", "S", "sde", "depth", "duration"]]
           if len(screen) else pd.DataFrame())
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    status = dict(generated_at=now, sector=70, stars_done=n_done, stars_total=a.sector_total,
                  frac_done=round(n_done / max(a.sector_total, 1), 4))
    (SITE / "data" / "v13_status.json").write_text(json.dumps(status, indent=1))

    sim_cols = ["label", "tic", "period", "S", "rp_earth", "fit_b", "fit_aR", "depth_odd", "depth_even", "verdict", "fwd_recovered"]
    sim_html = _table(sims, [c for c in sim_cols if c in sims.columns],
                      fmt={"period": lambda v: f"{v:.5f}", "S": lambda v: f"{v:.1f}",
                           "rp_earth": lambda v: f"{v:.2f}", "depth_odd": lambda v: f"{v*1e6:.0f}",
                           "depth_even": lambda v: f"{v*1e6:.0f}"}) if len(sims) else "<p>No simulations yet.</p>"
    top_html = _table(top, ["tic", "period", "S", "sde", "depth", "duration"],
                      fmt={"period": lambda v: f"{v:.5f}", "S": lambda v: f"{v:.1f}",
                           "sde": lambda v: f"{v:.1f}" if pd.notna(v) else "",
                           "depth": lambda v: f"{v*1e6:.0f}"}) if len(top) else "<p>Screen not started.</p>"

    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Astrolab v1.3 — USP &amp; second-planet search</title>
<style>
 body{{font-family:system-ui,sans-serif;margin:2rem auto;max-width:1000px;padding:0 1rem;color:#1a1a1a;line-height:1.5}}
 h1{{font-size:1.5rem}} h2{{margin-top:2rem}}
 img{{max-width:100%;border:1px solid #ddd;border-radius:6px}}
 table{{border-collapse:collapse;font-size:.85rem;margin:.5rem 0}} th,td{{border:1px solid #ccc;padding:4px 8px;text-align:right}}
 th{{background:#f0f3f7}} td:first-child,th:first-child{{text-align:left}}
 .verdict{{background:#eef6ee;border:1px solid #b5d8b5;border-radius:6px;padding:.6rem 1rem}}
 .muted{{color:#666;font-size:.85rem}} progress{{width:100%;height:1.2rem}}
</style></head><body>
<p><a href="index.html">← Astrolab home</a></p>
<h1>v1.3 search tracks: ultra-short-period &amp; second planets</h1>
<p class="muted">Generated {now} · sector-70 USP screen in progress · regenerate with <code>python -m scripts.v13_site</code></p>
<div class="verdict"><strong>Verdict:</strong> the new tracks recover planets the registered search cannot represent —
TOI-2431 b (P=0.224 d), K2-141, TOI-4527.01 (USP, cross-confirmed in TOI/pscomppars) and second planets
HD 25463 b+c, K2-285 b+c — with injections, inverted nulls and a 160-star field search bounding
false alarms. No new planet is claimed from the field sample; top hits vet as sinusoids/EBs.
See <code>docs/V13_VALIDATION_2026-12-13.md</code> in the repository.</div>

<h2>Folded light curves</h2>
<img src="assets/v13_folded_candidates.png" alt="Folded light curves: two recovered USP controls, EB suspect, sinusoid">
<h2>S distributions &amp; inverted nulls</h2>
<img src="assets/v13_S_distributions.png" alt="Field S distribution and real vs inverted S for USP controls">
<h2>Second-planet recovery</h2>
<img src="assets/v13_multi_recovery.png" alt="Catalogue vs found periods for multi-planet systems">
<h2>Candidate simulations (batman vs sine vs EB-at-2P)</h2>
{sim_html}
<p class="muted">chi² comparison plus odd/even depths decide the verdict column; every fitted candidate was
forward-injected into a quiet host (TIC 2733409) and recovered by the USP branch (<code>fwd_recovered</code>).</p>

<h2>Sector 70 USP screen — live progress (at generation time)</h2>
<p><span id="prog-text">{n_done} / {a.sector_total} stars</span></p>
<progress id="prog" max="{a.sector_total}" value="{n_done}"></progress>
<h3>Top screen hits so far (unvetted — inverted-null + odd/even vetting pending)</h3>
{top_html}
<p class="muted">Screening pass without prewhitening; hits get full re-runs. Thresholds are provisional
(not a registration): see the validation doc. <span id="gen"></span></p>
<script>
async function refresh(){{try{{const r=await fetch('data/v13_status.json');const s=await r.json();
 document.getElementById('prog').value=s.stars_done;
 document.getElementById('prog-text').textContent=s.stars_done+' / '+s.stars_total+' stars';
 document.getElementById('gen').textContent='Status generated '+s.generated_at;}}catch(e){{}}}}
refresh(); setInterval(refresh,30000);
</script>
</body></html>"""
    (SITE / "v13.html").write_text(page)
    (SITE / "data" / "v13_status.json").write_text(json.dumps(status, indent=1))
    print(f"wrote {SITE/'v13.html'} (screen {n_done}/{a.sector_total})")


if __name__ == "__main__":
    main()
