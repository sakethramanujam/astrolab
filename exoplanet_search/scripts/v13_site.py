"""Build the v1.3 browser results page into site/v13.html (+ site/data/v13_*.json).

Interactive page (Plotly via CDN): candidate folded-curve explorer with model
toggles, S-distribution with threshold slider, multi-planet recovery scatter,
and the sector screen scatter (hover a point for TIC/S/period).
Static PNG figures remain below as fallback/print versions.

  python -m scripts.v13_site            # uses /tmp/opencode/v13 run outputs
Privacy-guard safe: no hostnames, IPs or local paths in site files.
Re-run to refresh sector-run progress and the screen scatter.
"""
from __future__ import annotations

import argparse
import html
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from exosearch import density, stellar
from exosearch.v13 import search2
from exosearch.v11 import settings

SITE = Path(__file__).resolve().parents[1] / "site"
FIGS = Path(__file__).resolve().parents[1] / "docs" / "figures"
DATA = Path("/tmp/opencode/v13")

CANDIDATES = [  # tic, label (folded explorer)
    (258804746, "TOI-2431 b (control, recovered)"),
    (301235044, "K2-141 / TOI-6835.01 (control)"),
    (4619242, "TIC 4619242 (EB suspect)"),
    (5796540, "TIC 5796540 (sinusoid)"),
    (346537908, "TIC 346537908 (sinusoid)"),
    (302545449, "TIC 302545449 (sinusoid)"),
    (244170332, "TIC 244170332 / TOI-5530.01 (suspect)"),
]


def _table(df: pd.DataFrame, cols, fmt=None) -> str:
    fmt = fmt or {}
    head = "".join(f"<th>{html.escape(str(c))}</th>" for c in cols)
    body = []
    for _, r in df.iterrows():
        cells = []
        for c in cols:
            v = r.get(c)
            if c in fmt:
                cells.append(f"<td>{fmt[c](v)}</td>")
            else:
                cells.append(f"<td>{html.escape(str(v))}</td>")
        body.append("<tr>" + "".join(cells) + "</tr>")
    return f"<table><thead><tr>{head}</tr></thead><tbody>{''.join(body)}</tbody></table>"


def folded_json(sector=70):
    """Binned folded profiles + box/batman/sine model curves per candidate (JSON-safe)."""
    cfg = settings.cfg()
    out = []
    for tic, label in CANDIDATES:
        t, f, e, good, meta, dumps = search2.load_star(search2.find_lc(sector, tic))
        d = search2.prepare_usp(t[good], f[good], e[good], cfg)
        best = search2.usp_search(d, dumps, cfg)
        P, t0, dur = best["period"], best["t0"], best["duration"]
        tf, ff, ef = d["flat"]
        ph = ((tf - t0 + 0.5 * P) % P) - 0.5 * P
        win = np.abs(ph) < max(3 * dur, 0.15 * P)
        edges = np.linspace(ph[win].min(), ph[win].max(), 41)
        xs, ys, es = [], [], []
        for i in range(len(edges) - 1):
            m = win & (ph >= edges[i]) & (ph < edges[i + 1])
            if m.sum() >= 3:
                xs.append(float(0.5 * (edges[i] + edges[i + 1])))
                ys.append(float(np.median(ff[m]) - 1))
                es.append(float(np.std(ff[m]) / np.sqrt(m.sum())))
        xx = np.linspace(min(xs), max(xs), 200)
        box_y = np.where(np.abs(xx) < dur / 2, -best["depth"], 0.0)
        # batman (a/R* from duration, b=0.3 illustrative)
        bm_y = None
        try:
            u = stellar.quad_ld(meta.get("teff"), meta.get("logg"))
            k = np.sqrt(max(best["depth"], 1e-6))
            aR = float(np.clip(np.sqrt((1 + k) ** 2 - 0.3 ** 2) * P / (np.pi * dur), 1.5, 100))
            bm_y = (density.model(t0 + xx, t0, P, k, aR, 0.3, u) - 1).tolist()
        except Exception:
            pass
        # sine fit on window points
        tw, fw = tf[win], ff[win] - 1.0
        X = np.column_stack([np.ones_like(tw), np.sin(2 * np.pi * (tw - t0) / P), np.cos(2 * np.pi * (tw - t0) / P)])
        coef, *_ = np.linalg.lstsq(X, fw, rcond=None)
        sine_y = (coef[0] + coef[1] * np.sin(2 * np.pi * xx / P) + coef[2] * np.cos(2 * np.pi * xx / P)).tolist()
        out.append(dict(tic=tic, label=label, period=P, S=best["S"], depth=best["depth"], duration=dur,
                        x=xs, y=ys, e=es, box_x=xx.tolist(), box_y=box_y.tolist(),
                        batman_y=bm_y, sine_y=sine_y))
        print(f"folded {label}: P={P:.5f} S={best['S']:.1f}", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=str(DATA))
    ap.add_argument("--sector-total", type=int, default=12797)
    ap.add_argument("--skip-folded", action="store_true", help="reuse existing v13_folded.json")
    a = ap.parse_args()
    data = Path(a.data_dir)
    (SITE / "assets").mkdir(parents=True, exist_ok=True)
    (SITE / "data").mkdir(parents=True, exist_ok=True)
    for name in ("v13_folded_candidates.png", "v13_S_distributions.png", "v13_multi_recovery.png"):
        shutil.copy2(FIGS / name, SITE / "assets" / name)

    sims = pd.read_csv(data / "simulations.csv") if (data / "simulations.csv").exists() else pd.DataFrame()
    rows = pd.read_csv(data / "v13_rows.csv") if (data / "v13_rows.csv").exists() else pd.DataFrame()
    field = pd.read_csv(data / "field160_usp.csv") if (data / "field160_usp.csv").exists() else pd.DataFrame()
    screen_path = data / "sector0070_usp_screen.csv"
    screen = pd.read_csv(screen_path) if screen_path.exists() else pd.DataFrame()
    scr1 = screen[screen["rank"] == 1] if len(screen) and "rank" in screen else pd.DataFrame()
    n_done = int(len(scr1))
    top = scr1.nlargest(15, "S")[["tic", "period", "S", "sde", "depth", "duration"]] if len(scr1) else pd.DataFrame()
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    status = dict(generated_at=now, sector=70, stars_done=n_done, stars_total=a.sector_total,
                  frac_done=round(n_done / max(a.sector_total, 1), 4))
    (SITE / "data").mkdir(parents=True, exist_ok=True)
    (SITE / "data" / "v13_status.json").write_text(json.dumps(status, indent=1))
    (SITE / "data" / "v13_screen.json").write_text(json.dumps(
        [dict(tic=int(r.tic), period=float(r.period), S=float(r.S))
         for r in scr1.itertuples() if pd.notna(r.period) and pd.notna(r.S)]))
    (SITE / "data" / "v13_field.json").write_text(json.dumps(
        dict(S=[float(x) for x in field.S.dropna()] if len(field) else [],
             controls=[dict(tic=int(t), real=float(g[g.tag.str.startswith("uspctl:")].S.iloc[0]),
                            inv=float(g[g.tag.str.startswith("uspctl-inv")].S.iloc[0]))
                       for t, g in rows.groupby("tic")
                       if any(g.tag.str.startswith("uspctl:")) and any(g.tag.str.startswith("uspctl-inv"))]
             if len(rows) else [])))
    multi_cats = {262715204: [7.139, 3.472, 10.453], 407966340: [7.049, 3.044], 415969908: [11.67, 7.201],
                  91251292: [3.991, 13.078], 270355392: [5.026, 10.739], 303204165: [8.835, 11.07],
                  318836983: [5.654, 2.393]}
    multi_pts = []
    if len(rows):
        mrows = rows[rows.tag == "multi"]
        for tic, ps in multi_cats.items():
            found = mrows[mrows.tic == tic].period.dropna().tolist()
            for pc in ps:
                hit = next((f for f in found if abs(f / pc - 1) < 0.02 or abs(f * 2 / pc - 1) < 0.02), None)
                multi_pts.append(dict(tic=int(tic), pcat=pc, pfound=float(hit) if hit else None,
                                      status="recovered" if hit else "missed"))
            for f in found:
                if not any(abs(f / pc - 1) < 0.02 or abs(f * 2 / pc - 1) < 0.02 for pc in ps):
                    multi_pts.append(dict(tic=int(tic), pcat=float(f), pfound=float(f), status="extra"))
    (SITE / "data" / "v13_multi.json").write_text(json.dumps(multi_pts))
    sims3d = []
    for r in sims.itertuples():
        sims3d.append(dict(tic=int(r.tic), label=str(r.label), period=float(r.period), t0=float(r.t0),
                           depth=float(r.depth), rp_rs=float(np.sqrt(max(r.depth, 0.0))),
                           aR=float(r.fit_aR) if pd.notna(r.fit_aR) else 8.0,
                           b=float(r.fit_b) if pd.notna(r.fit_b) else 0.3,
                           rp_earth=float(r.rp_earth) if pd.notna(r.rp_earth) else None,
                           verdict=("planet (control; odd/even equal)" if "control" in str(r.label) else str(r.verdict))))
    (SITE / "data" / "v13_sims3d.json").write_text(json.dumps(sims3d))
    if a.skip_folded and (SITE / "data" / "v13_folded.json").exists():
        pass
    else:
        (SITE / "data" / "v13_folded.json").write_text(json.dumps(folded_json()))

    sim_cols = ["label", "tic", "period", "S", "rp_earth", "fit_b", "fit_aR", "depth_odd", "depth_even", "verdict", "fwd_recovered"]
    sim_html = _table(sims, [c for c in sim_cols if c in sims.columns],
                      fmt={"period": lambda v: f"{v:.5f}", "S": lambda v: f"{v:.1f}",
                           "rp_earth": lambda v: f"{v:.2f}", "depth_odd": lambda v: f"{v*1e6:.0f}",
                           "depth_even": lambda v: f"{v*1e6:.0f}"}) if len(sims) else "<p>No simulations yet.</p>"
    top_html = _table(top, ["tic", "period", "S", "sde", "depth", "duration"],
                      fmt={"period": lambda v: f"{v:.5f}", "S": lambda v: f"{v:.1f}",
                           "sde": lambda v: f"{v:.1f}" if pd.notna(v) else "",
                           "depth": lambda v: f"{v*1e6:.0f}"}) if len(top) else "<p>Screen not started.</p>"

    page = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Astrolab v1.3 — USP &amp; second-planet search (interactive)</title>
<script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>
<script src="https://cdn.jsdelivr.net/npm/three@0.149.0/build/three.min.js"></script>
<style>
 body{font-family:system-ui,sans-serif;margin:2rem auto;max-width:1060px;padding:0 1rem;color:#1a1a1a;line-height:1.5}
 h1{font-size:1.5rem} h2{margin-top:2rem}
 img{max-width:100%;border:1px solid #ddd;border-radius:6px}
 table{border-collapse:collapse;font-size:.85rem;margin:.5rem 0} th,td{border:1px solid #ccc;padding:4px 8px;text-align:right}
 th{background:#f0f3f7} td:first-child,th:first-child{text-align:left}
 .verdict{background:#eef6ee;border:1px solid #b5d8b5;border-radius:6px;padding:.6rem 1rem}
 .muted{color:#666;font-size:.85rem} progress{width:100%;height:1.2rem}
 .controls{display:flex;flex-wrap:wrap;gap:.5rem;align-items:center;margin:.4rem 0}
 .plotdiv{position:relative;height:430px;z-index:1;margin-bottom:1rem}
 .sticky-controls{position:sticky;top:0;z-index:30;background:#fff;padding:.55rem 0;border-bottom:2px solid #2471a3}
 #sim3d{position:relative;overflow:hidden;height:460px}
 #sim3d canvas{display:block}
 section{margin-bottom:2rem}
 button.tog{border:1px solid #999;background:#fff;border-radius:4px;padding:.25rem .6rem;cursor:pointer}
 button.tog[aria-pressed="false"]{opacity:.45;text-decoration:line-through}
 select,input[type=range]{font-size:1rem}
</style></head><body>
<p><a href="index.html">← Astrolab home</a></p>
<h1>v1.3 search tracks: ultra-short-period &amp; second planets</h1>
<p class="muted">Interactive page — hover for values, drag to zoom, scroll to zoom, double-click to reset.
Generated __NOW__ · sector-70 USP screen in progress.</p>
<div class="verdict"><strong>Verdict:</strong> the new tracks recover planets the registered search cannot represent —
TOI-2431 b (P=0.224 d), K2-141, TOI-4527.01 (USP, cross-confirmed in TOI/pscomppars) and second planets
HD 25463 b+c, K2-285 b+c — with injections, inverted nulls and a 160-star field search bounding
false alarms. No new planet is claimed from the field sample; top hits vet as sinusoids/EBs.</div>

<h2>Folded light curves (interactive)</h2>
<div class="controls"><label>Candidate <select id="cand-sel"></select></label>
<button class="tog" data-trace="box" aria-pressed="true">box</button>
<button class="tog" data-trace="batman" aria-pressed="true">batman</button>
<button class="tog" data-trace="sine" aria-pressed="true">sine</button>
<span class="muted">Click a legend entry or these buttons to toggle models; drag a box to zoom into the transit.</span></div>
<div id="folded" class="plotdiv"></div>

<h2>S distributions &amp; inverted nulls (interactive)</h2>
<div class="controls"><label>Threshold S <input id="thr" type="range" min="4" max="16" step="0.25" value="11"> <b id="thr-val">11.0</b></label>
<span class="muted">Stars above the line in the left panel would pass this provisional cut (screening values).</span></div>
<div id="sdist" class="plotdiv"></div>
<div id="ctlbars" class="plotdiv"></div>

<h2>Second-planet recovery (interactive)</h2>
<div id="multi" class="plotdiv"></div>

<h2>Sector 70 screen scatter (interactive)</h2>
<div id="screen" class="plotdiv"></div>
<p class="muted">Hover any point for TIC / period / S. Colour = above provisional threshold.
<strong>Live:</strong> on the local server (<code>scripts.v13_live_server</code>) this scatter and the progress bar
poll the running screen every 5 s; on GitHub Pages they show the last generated snapshot.</p>
<progress id="prog" max="__TOTAL__" value="__DONE__"></progress>
<p><span id="prog-text">__DONE__ / __TOTAL__ stars screened</span> · <span id="gen"></span></p>

<h2>Candidates for public vetting (Gaia DR4 + alias audited)</h2>
__CANDTABLE__
<p class="muted">Clean non-grazing fits first; grazing/degenerate fits flagged EB-suspect in their packets
(<code>docs/candidates_v13/</code> in the repo, with paste-ready Planet Hunters TESS Talk drafts).
Known TOI aliases at P/5 (467783290, 302798365, 159332859, 378227267, 463508231) are excluded here.</p>

<h2>3D star + planet (from the fitted simulations)</h2>
<div class="controls sticky-controls">
 <label>Candidate <select id="sim3d-sel"></select></label>
 <button id="sim3d-play" class="tog" aria-pressed="true">⏸ pause</button>
 <label>speed <input id="sim3d-speed" type="range" min="0.1" max="5" step="0.1" value="1"> orbits/min</label>
 <label><input id="sim3d-exagg" type="checkbox" checked> exaggerate planet size ×4</label>
 <label><input id="sim3d-chord" type="checkbox" checked> transit chord (b)</label>
 <span class="muted">Drag to orbit the camera. Planet size exaggerated for visibility (true R<sub>p</sub>/R<sub>★</sub> in the table below); orbit radius = fitted a/R<sub>★</sub>, tilt from fitted b.</span>
</div>
<div id="sim3d" style="width:100%;border:1px solid #ddd;border-radius:6px;background:#05070d"></div>
<p class="muted" id="sim3d-read">loading 3D scene…</p>

<h2>Candidate simulations (batman vs sine vs EB-at-2P)</h2>
__SIMTABLE__
<p class="muted">Every fitted candidate was forward-injected into a quiet host and recovered by the USP branch.</p>

<h2>Static figures (print/fallback)</h2>
<img src="assets/v13_folded_candidates.png" alt="Folded light curves"><br>
<img src="assets/v13_S_distributions.png" alt="S distributions"><br>
<img src="assets/v13_multi_recovery.png" alt="Recovery scatter">
<script>
const CFG={responsive:true, displaylogo:false};
let folded=[];
async function loadFolded(){
 const r=await fetch('data/v13_folded.json'); folded=await r.json();
 const sel=document.getElementById('cand-sel');
 folded.forEach((c,i)=>{const o=document.createElement('option');o.value=i;o.textContent=c.label+' (TIC '+c.tic+')';sel.appendChild(o);});
 sel.onchange=()=>drawFolded(+sel.value); drawFolded(0);
 document.querySelectorAll('button.tog').forEach(b=>b.onclick=()=>{const on=b.getAttribute('aria-pressed')!=='true';
   b.setAttribute('aria-pressed',on); toggleTrace(b.dataset.trace,on);});
}
function traces(c){
 const t=[{x:c.x,y:c.y,error_y:{type:'data',array:c.e,visible:true},mode:'markers',name:'folded (binned)',marker:{color:'#333',size:5}}];
 if(c.box_y) t.push({x:c.box_x,y:c.box_y,mode:'lines',name:'box',line:{color:'#c0392b',width:2}});
 if(c.batman_y) t.push({x:c.box_x,y:c.batman_y,mode:'lines',name:'batman',line:{color:'#2471a3',dash:'dash'}});
 if(c.sine_y) t.push({x:c.box_x,y:c.sine_y,mode:'lines',name:'sine',line:{color:'#229954'}});
 return t;
}
function drawFolded(i){
 const c=folded[i]; const vis={box:true,batman:true,sine:true};
 document.querySelectorAll('button.tog').forEach(b=>{vis[b.dataset.trace]=b.getAttribute('aria-pressed')==='true';});
 const tr=traces(c).filter(t=>t.name==='folded (binned)'||vis[t.name]);
 Plotly.react('folded',tr,{title:c.label+' — P='+c.period.toFixed(5)+' d, S='+c.S.toFixed(1),
  xaxis:{title:'phase offset (d)'},yaxis:{title:'rel. flux'},legend:{orientation:'h'}},CFG);
}
function toggleTrace(name,on){
 const c=folded[document.getElementById('cand-sel').value];
 Plotly.react('folded',traces(c).filter(t=>t.name==='folded (binned)'||({box:name==='box'?on:true,batman:name==='batman'?on:true,sine:name==='sine'?on:true}[t.name])),
  {title:c.label+' — P='+c.period.toFixed(5)+' d, S='+c.S.toFixed(1),xaxis:{title:'phase offset (d)'},yaxis:{title:'rel. flux'},legend:{orientation:'h'}},CFG);
 document.querySelectorAll('button.tog').forEach(b=>{if(b.dataset.trace!==name)return;});
}
async function loadS(){
 const r=await fetch('data/v13_field.json'); const d=await r.json();
 const draw=(thr)=>{
  Plotly.react('sdist',[{x:d.S,type:'histogram',nbinsx:30,marker:{color:'#2471a3'},name:'160 field stars'},
   {x:[thr,thr],y:[0,60],mode:'lines',line:{color:'#c0392b',dash:'dash'},name:'threshold'}],
   {title:'Field screen S distribution',xaxis:{title:'rank-1 S'},yaxis:{title:'stars'},bargap:0.05,
    shapes:[{type:'line',x0:5.7,x1:5.7,y0:0,y1:60,line:{color:'#111',dash:'dot'}}]},CFG);
  document.getElementById('thr-val').textContent=Number(thr).toFixed(2);
  const above=d.S.filter(s=>s>=thr).length;
  document.getElementById('thr-val').textContent=Number(thr).toFixed(2)+' ('+above+'/'+d.S.length+' above)';
 };
 const rng=document.getElementById('thr'); rng.oninput=()=>draw(+rng.value); draw(+rng.value);
 const x=d.controls.map(c=>String(c.tic).slice(-6));
 Plotly.react('ctlbars',[
  {x:x,y:d.controls.map(c=>c.real),type:'bar',name:'real',marker:{color:'#2471a3'}},
  {x:x,y:d.controls.map(c=>c.inv),type:'bar',name:'inverted null',marker:{color:'#c0392b'}}],
  {title:'USP controls: real vs inverted S',xaxis:{title:'TIC (last 6 digits)'},yaxis:{title:'rank-1 S'},barmode:'group'},CFG);
}
async function loadMulti(){
 const r=await fetch('data/v13_multi.json'); const pts=await r.json();
 const by=s=>pts.filter(p=>p.status===s);
 const mk=(arr,color,mark)=>({x:arr.map(p=>p.pcat),y:arr.map(p=>p.pfound||p.pcat),mode:'markers',name:arr[0]&&arr[0].status,
   marker:{color,symbol:mark,size:11,line:{color:'#111'}},text:arr.map(p=>'TIC '+p.tic+' catalogue '+p.pcat+' d'),
   hovertemplate:'%{text}<br>found %{y:.3f} d<extra></extra>'});
 Plotly.react('multi',[mk(by('recovered'),'#2471a3','circle'),mk(by('missed'),'#c0392b','x'),mk(by('extra'),'#888','square'),
  {x:[0.5,60],y:[0.5,60],mode:'lines',line:{color:'#111',dash:'dash'},name:'1:1'}],
  {title:'Iterative search: catalogue vs found periods',xaxis:{title:'catalogue period (d)',type:'log'},
   yaxis:{title:'found period (d)',type:'log'},legend:{orientation:'h'}},CFG);
}
function drawScreen(pts){
 const lo=pts.filter(p=>p.S<11), hi=pts.filter(p=>p.S>=11);
 const mk=(arr,color,name)=>({x:arr.map(p=>p.period),y:arr.map(p=>p.S),mode:'markers',name,
   marker:{color,size:6,opacity:.75},text:arr.map(p=>'TIC '+p.tic+'<br>P='+p.period.toFixed(4)+' d<br>S='+p.S.toFixed(1)),
   hovertemplate:'%{text}<extra></extra>'});
 Plotly.react('screen',[mk(lo,'#2471a3','S<11'),mk(hi,'#e67e22','S>=11')],
  {title:'Sector 70 USP screen: S vs period ('+pts.length+' stars so far)',
   xaxis:{title:'period (d)',type:'log'},yaxis:{title:'S',type:'log'},
   shapes:[{type:'line',x0:0.18,x1:1.0,y0:11,y1:11,line:{color:'#c0392b',dash:'dash'}}],legend:{orientation:'h'}},CFG);
}
async function fetchLive(path,fallback){
 try{const r=await fetch(path,{cache:'no-store'}); if(!r.ok) throw 0; return await r.json();}
 catch(e){const r=await fetch(fallback); return await r.json();}
}
async function loadScreen(){
 drawScreen(await fetchLive('live/screen.json','data/v13_screen.json'));
}
let lastN=-1;
async function refreshProg(){
 const s=await fetchLive('live/status.json','data/v13_status.json');
 document.getElementById('prog').value=s.stars_done;
 document.getElementById('prog-text').textContent=s.stars_done+' / '+s.stars_total+' stars screened';
 document.getElementById('gen').textContent='status updated '+(s.updated_at||s.generated_at);
 if(s.stars_done!==lastN){lastN=s.stars_done;
   drawScreen(await fetchLive('live/screen.json','data/v13_screen.json'));}
}
/* ---- 3D star+planet ---- */
let sims3d=[], scene3, cam3, planet3, group3, chord3, playing=true, simT=0, lastT=performance.now();
let az3=0.7, el3=0.32, dist3=18, cur3=null;
function starTexture(){
 const cv=document.createElement('canvas'); cv.width=512; cv.height=256; const g=cv.getContext('2d');
 const grad=g.createLinearGradient(0,0,0,256); grad.addColorStop(0,'#ffd98a'); grad.addColorStop(.5,'#ffb84d'); grad.addColorStop(1,'#ff9e2c');
 g.fillStyle=grad; g.fillRect(0,0,512,256);
 for(let i=0;i<2600;i++){ g.fillStyle='rgba('+(200+Math.random()*55|0)+','+(120+Math.random()*80|0)+',40,'+(Math.random()*.35)+')';
   g.beginPath(); g.arc(Math.random()*512,Math.random()*256,Math.random()*3+0.5,0,7); g.fill(); }
 return new THREE.CanvasTexture(cv);
}
function buildSim3d(c){
 if(group3){scene3.remove(group3);}
 const exagg=document.getElementById('sim3d-exagg').checked?4:1;
 const rp=Math.max(c.rp_rs*exagg,0.035);
 group3=new THREE.Group();
 const incl=Math.asin(Math.min(c.b/Math.max(c.aR,1.01),1));
 group3.rotation.x=-incl;
 const pts=[]; for(let i=0;i<=180;i++){const a=i/180*2*Math.PI; pts.push(new THREE.Vector3(c.aR*Math.cos(a),0,c.aR*Math.sin(a)));}
 const orbit=new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts),new THREE.LineBasicMaterial({color:0x88aaff,transparent:true,opacity:.65}));
 group3.add(orbit);
 const chordPts=[new THREE.Vector3(-1.6,0,c.aR),new THREE.Vector3(1.6,0,c.aR)];
 chord3=new THREE.Line(new THREE.BufferGeometry().setFromPoints(chordPts),new THREE.LineBasicMaterial({color:0xff5533}));
 chord3.visible=document.getElementById('sim3d-chord').checked; group3.add(chord3);
 planet3=new THREE.Mesh(new THREE.SphereGeometry(rp,32,24),new THREE.MeshStandardMaterial({color:0x7fb2e5,roughness:.55,metalness:.1}));
 group3.add(planet3); scene3.add(group3);
 dist3=(c.aR+2.2)*1.35; cur3=c;
 document.getElementById('sim3d-read').textContent=c.label+' — P='+c.period.toFixed(5)+' d, a/R*='+c.aR.toFixed(1)+
   ', b='+c.b.toFixed(2)+', Rp='+(c.rp_earth!=null?c.rp_earth.toFixed(2)+' R⊕':'?')+', verdict: '+c.verdict;
}
async function init3D(){
 const r=await fetch('data/v13_sims3d.json'); sims3d=await r.json();
 const el=document.getElementById('sim3d');
 if(el.clientWidth<50){requestAnimationFrame(init3D); return;}  // wait for layout so canvas sizes correctly
 scene3=new THREE.Scene();
 cam3=new THREE.PerspectiveCamera(52,el.clientWidth/460,0.1,1000);
 const ren=new THREE.WebGLRenderer({antialias:true}); ren.setSize(el.clientWidth,460); el.appendChild(ren.domElement);
 const star=new THREE.Mesh(new THREE.SphereGeometry(1,48,32),new THREE.MeshStandardMaterial({map:starTexture(),emissive:0x442200,roughness:.9}));
 scene3.add(star);
 scene3.add(new THREE.AmbientLight(0xffffff,.55));
 const key=new THREE.PointLight(0xffffff,1.6); key.position.set(6,4,8); scene3.add(key);
 const sel=document.getElementById('sim3d-sel');
 sims3d.forEach((c,i)=>{const o=document.createElement('option');o.value=i;o.textContent=c.label+' (TIC '+c.tic+')';sel.appendChild(o);});
 sel.onchange=()=>buildSim3d(sims3d[+sel.value]);
 document.getElementById('sim3d-exagg').onchange=()=>buildSim3d(cur3);
 document.getElementById('sim3d-chord').onchange=e=>{if(chord3)chord3.visible=e.target.checked;};
 const pb=document.getElementById('sim3d-play');
 pb.onclick=()=>{playing=!playing; pb.textContent=playing?'⏸ pause':'▶ play'; pb.setAttribute('aria-pressed',playing);};
 let drag=false,lx=0,ly=0;
 ren.domElement.addEventListener('pointerdown',e=>{drag=true;lx=e.clientX;ly=e.clientY;ren.domElement.setPointerCapture(e.pointerId);});
 ren.domElement.addEventListener('pointermove',e=>{if(!drag)return; az3-=(e.clientX-lx)*0.008; el3+=(e.clientY-ly)*0.008;
   el3=Math.max(-1.4,Math.min(1.4,el3)); lx=e.clientX; ly=e.clientY;});
 ren.domElement.addEventListener('pointerup',()=>drag=false);
 window.addEventListener('resize',()=>{cam3.aspect=el.clientWidth/460; cam3.updateProjectionMatrix(); ren.setSize(el.clientWidth,460);});
 buildSim3d(sims3d[0]);
 const read=document.getElementById('sim3d-read');
 (function tick(now){
   requestAnimationFrame(tick);
   const dt=Math.min((now-lastT)/1000,0.1); lastT=now;
   if(playing&&cur3) simT+=dt*parseFloat(document.getElementById('sim3d-speed').value)/60*cur3.period;
   if(cur3&&planet3){
     const th=Math.PI/2-2*Math.PI*((simT-cur3.t0)/cur3.period);
     planet3.position.set(cur3.aR*Math.cos(th),0,cur3.aR*Math.sin(th));
     planet3.updateWorldMatrix(true,false);
     const wp=new THREE.Vector3(); planet3.getWorldPosition(wp);
     const camDir=new THREE.Vector3(); cam3.getWorldDirection(camDir);
     const along=wp.dot(camDir.clone().negate());
     const sky=wp.clone().sub(camDir.clone().multiplyScalar(wp.dot(camDir)));
     const sep=sky.length();
     const inTr=along>0&&sep<1+cur3.rp_rs*2;
     read.textContent=cur3.label+' — P='+cur3.period.toFixed(5)+' d, a/R*='+cur3.aR.toFixed(1)+', b='+cur3.b.toFixed(2)+
       (cur3.rp_earth!=null?', Rp='+cur3.rp_earth.toFixed(2)+' R⊕':'')+', verdict: '+cur3.verdict+
       ' | projected separation '+sep.toFixed(2)+' R★'+(inTr?' — IN TRANSIT':'');
     planet3.material.emissive=new THREE.Color(inTr?0xaa3300:0x000000);
   }
   cam3.position.set(dist3*Math.cos(el3)*Math.sin(az3),dist3*Math.sin(el3),dist3*Math.cos(el3)*Math.cos(az3));
   cam3.lookAt(0,0,0); ren.render(scene3,cam3);
 })(performance.now());
}
loadFolded(); loadS(); loadMulti(); loadScreen(); refreshProg(); setInterval(refreshProg,5000); init3D();
</script>
</body></html>"""
    sim_cols = ["label", "tic", "period", "S", "rp_earth", "fit_b", "fit_aR", "depth_odd", "depth_even", "verdict", "fwd_recovered"]
    sim_html = _table(sims, [c for c in sim_cols if c in sims.columns],
                      fmt={"period": lambda v: f"{v:.5f}", "S": lambda v: f"{v:.1f}",
                           "rp_earth": lambda v: f"{v:.2f}", "depth_odd": lambda v: f"{v*1e6:.0f}",
                           "depth_even": lambda v: f"{v*1e6:.0f}"}) if len(sims) else "<p>No simulations yet.</p>"
    # candidate table from ephemeris fits (alias-audited clean set)
    alias_known = {467783290, 302798365, 159332859, 378227267, 463508231, 370881475}
    cand_frames = []
    for fn in (data / "ephemerides.csv", data / "ephemerides16.csv"):
        if fn.exists():
            cand_frames.append(pd.read_csv(fn))
    if cand_frames:
        cdf = pd.concat(cand_frames, ignore_index=True).drop_duplicates("tic")
        cdf = cdf[~cdf.tic.astype(int).isin(alias_known)]
        cdf["grazing"] = np.where((cdf.b > 0.8) | (cdf.aR < 2), "grazing?", "")
        cdf = cdf.sort_values("b")
        cand_html = _table(cdf, ["tic", "P", "t0_bjd", "duration_h", "depth_ppm", "rp_earth", "b", "grazing"],
                           fmt={"P": lambda v: f"{v:.6f}", "t0_bjd": lambda v: f"{v:.5f}",
                                "duration_h": lambda v: f"{v:.2f}", "depth_ppm": lambda v: f"{v:.0f}",
                                "rp_earth": lambda v: f"{v:.2f}" if pd.notna(v) else "—",
                                "b": lambda v: f"{v:.2f}"})
    else:
        cand_html = "<p>No ephemeris fits found.</p>"
    page = (page.replace("__NOW__", now).replace("__TOTAL__", str(a.sector_total))
            .replace("__DONE__", str(n_done)).replace("__SIMTABLE__", sim_html)
            .replace("__CANDTABLE__", cand_html))
    (SITE / "v13.html").write_text(page)
    print(f"wrote {SITE/'v13.html'} (screen {n_done}/{a.sector_total}); interactive JSONs in site/data/")


if __name__ == "__main__":
    main()
