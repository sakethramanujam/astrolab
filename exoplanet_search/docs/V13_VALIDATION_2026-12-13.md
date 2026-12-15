# v1.3 methodology validation 2026-12-13

New methodology (`exosearch/v13/search2.py`, tasks T1+T3 of
`V13_PLAN_2026-12-13.md`): a native-2-min USP branch (P∈[0.18,1] d,
durations 0.36–2.4 h, 0.3 d biweight, frequency-uniform grid) plus an
iterative mask-and-research loop on the registered v1.1 search.
Hypothesis: both recover populations the registered search structurally
cannot — P<0.5 d planets (grid floor) and second planets (one-peak storage).

Runner: `scripts/v13_validate.py`; raw rows in the run output
(`v13_rows.csv`, 79 rows). Controls independently verified against local
ExoFOP/pscomppars (TOI-4522.01 is FP, TOI-5320.01 APC — signals recovered,
dispositions caveat them). Figures: `scripts/v13_plots.py` →
`docs/figures/v13_*.png`; candidate model simulations:
`scripts/v13_simulate.py` (batman vs sine vs EB-at-2P chi² + forward
injection into a quiet host — controls classify planet, TIC 4619242 EB,
field sinusoids sine; forward-sims all recovered).

![Folded light curves: two recovered USP controls, the EB suspect, and a sinusoid](figures/v13_folded_candidates.png)

![Left: 160-star field screen S distribution with provisional threshold. Right: USP controls real vs inverted S — failures (278.01, 5530.01) have inverted ≈ real](figures/v13_S_distributions.png)

![Iterative search catalogue vs found periods for the 7 multi systems](figures/v13_multi_recovery.png)

## 1. Injections (hypothesis test, old vs new)

Box transits injected into real S70 light curves (pre-detrend), 3 hosts ×
{P=0.35 d, depth 0.15%} and {P=0.80 d, depth 0.10%}:

| config | USP branch (new) | Registered grid (old) |
|---|---|---|
| P=0.35 d | **6/6 rank-1 exact period**, S=55–115 | returns **2P alias 0.7001 d flagged `secondary`** — not recovered |
| P=0.80 d | 6/6 exact, S=29–64 | recovered (as expected, in-grid) |

Uninjected same-star controls: max rank-1 S = 5.7.

## 2. Known USP planets (sector 70, P<0.5 d — all invisible to the old grid)

| TOI | P_cat (d) | Found (d) | S | xref verdict |
|---|---|---|---|---|
| 2431.01 (CP) | 0.2242 | 0.22420 | 19.1 | period match TOI + pscomppars "TOI-2431 b" |
| 6835.01 K2-141 (KP) | 0.2803 | 0.28037 | 14.7 | period match TOI + pscomppars |
| 4527.01 (confirmed) | 0.3994 | 0.39954 | 10.8 | period match TOI + pscomppars |
| 5320.01 (APC) | 0.3852 | 0.38521 | 17.7 | period match TOI (signal real, disposition ambiguous) |
| 4644.01 (doubtful PC) | 0.3182 | 0.31816 | 9.5 | period match TOI |
| 4522.01 (**FP**) | 0.3643 | 0.36430 | 7.8 | period match TOI — detection ≠ planet; blend vetting must reject |
| 5530.01 | 0.4774 | 0.23723 | 7.1 | **half-period alias** (xref harmonic:2); inverted null equally strong → symmetric signal, suspect |
| 278.01 | 0.299 | 0.3498 (rank-1), 0.2997 (rank-2, S=4.1) | 9.5 | rank-1 is sinusoidal variability: inverted null reproduces it at same P, S=9.4 |

**6/8 exact at rank-1, 1 harmonic alias, 1 variability-dominated** — with the
failures correctly diagnosable from the inverted nulls.

## 3. Second planets (iterative track, sector-70 multi-TOI systems)

| System | Catalogue P (d) | Recovered by rank | xref |
|---|---|---|---|
| K2-285 (4538) | 7.139 / 3.472 / 10.453 | rank1=3.467 ✓, rank2=7.142 ✓ | pscomppars K2-285 b/c/e (KP) |
| HD 25463 (554) | 7.049 / 3.044 | rank1=7.050 ✓, rank2=3.044 ✓ | pscomppars HD 25463 b/c (CP) |
| TOI-233 (415969908) | 11.67 / 7.201 | rank1=7.203 ✓, rank2=11.526 ✓ (1.2%) | TOI period match |
| TOI-4639 (91251292) | 3.991 / 13.078 | rank2=3.991 ✓; rank1=6.506 = **half-period alias of 13.078** | TOI harmonic:2 |
| TOI-5532 (318836983) | 5.654 / 2.393 | rank1=5.653 ✓, rank2 missed | pscomppars TOI-5532 b |
| TOI-4643 (270355392) | 5.026 / 10.739 | **missed** (best S=4.8 noise) | — |
| TOI-4647 (303204165) | 8.835 / 11.07 | **missed** (found 7.467 d, no catalogue match) | — |

Inverted-null iterative runs: max rank-1 S = 4.8 (real rank-2 planets:
S=5.7–7.7). **4 systems fully recovered, 1 partial, 2 missed** — misses are
weak/absent in single-sector S70 data, consistent with the literature.

## 4. Blind field search (160 random S70 stars, USP branch)

S quantiles: median 5.4, 95th pct 9.2, max 20.8. Top-8 hits cross-referenced
(`xref.py` vs TOI/CTOI/pscomppars) and inverted-null tested:

- **7 of top 8 are sinusoids**: inverted S ≈ real S at the same period
  (e.g. 12.3 vs 12.1, 11.8 vs 11.6) — rotators/pulsators/ellipsoidals,
  most with duration at the grid edge (0.10 d) and/or depths >1%.
- Top hit TIC 4619242 (P=0.717 d, S=20.8, depth 0.45%) passes the inverted
  test (8.5 at a *different* period) and is box-like (box R²=0.031 ≫ sine
  R²=0.004), **but odd/even depths are 9,287 vs 1,062 ppm** — an EB at
  2P≈1.434 d; 0.717 d is also the 6th harmonic of known TOI-5295.01
  (4.302 d, APC). Correctly **rejected as a new planet** by odd/even vetting.
- **No new planet claimed from the field sample.** Every top hit is
  explained by variability, EB aliasing, or a known TOI — the vetting chain
  (inverted null + odd/even + xref) works.

## 5. Thresholds learned (provisional, small-n — not a registration)

- USP rank-1: uninjected/inverted field max S≈5.7 (n=14); recovered real
  planets S=9.5–19.1, but same-star inverted nulls of USP hosts reach
  S≈10 at the true period (detrending interaction) — so require
  **S ≳ 11 AND real-S > same-star inverted-S**, plus odd/even and
  duration-not-at-grid-edge. Injections at S≥29 are unambiguous.
- Iterative rank-2: inverted max S≈4.8; recovered second planets S=5.7–7.7
  in this sample — rank-2 candidates need the full vetting suite, not S alone.

## 6. Verdict

The new methodology **works**: it recovers planets the registered search
cannot represent (P<0.5 d: TOI-2431 b, K2-141, TOI-4527.01 — all confirmed
in pscomppars/TOI by independent cross-reference) and second planets it
discards (HD 25463 b+c, K2-285 b+c, TOI-233.01/.02), with injections,
inverted nulls, and field controls bounding its false-alarm behaviour.
Failures (278.01 variability, 5530.01 symmetric signal, TIC 4619242 EB,
4643/4647 misses) are detected by the vetting chain rather than published
as planets. Next: T8 calibration (own nulls at scale) before any candidate
claim; T2 pulsation fork for the sinusoidal field population.

## 7. Sector-70 full screen + 5 multi-sector-confirmed candidates (added later same day)

Full-sector USP screen (12,797 stars, `scripts/v13_run.py`, no-prewhiten
screening pass): median S=5.3; 777 rows are detrend failures (depth>10%,
excluded downstream); 816 clean-depth rows at S≥8, of which only 31
period-match TOI/CTOI/pscomppars (the rest are EBs/variables, as expected).

Vetting pass (`scripts/v13_vet_screen.py`) on the 116 unmatched hits with
S≥11, depth<2%, duration off the grid edge — full-prewhiten re-run + inverted
null + odd/even + sine-vs-box: **9 pass all filters**. Deep vetting
(`scripts/v13_deepvet_candidates.py`): none are in Kostov+2025 or Prša+2022
EB catalogues; difference-image centroids (S70 TPFs fetched from MAST) fail
3 (22987989: 0.98 px @ 41σ; 118818822: 0.74 px @ 10σ; 337025682: darkest
pixel 4.7 px away).

Multi-sector confirmation (`scripts/v13_multisector.py` + per-sector local
USP searches on MAST-downloaded SPOC light curves): fixed-ephemeris forced
fits fail at distant sectors from period drift alone (phase smear over
~2,000 cycles), but per-sector local searches at the candidate period
confirm **5 of the 6 centroid-clean candidates at consistent depths**:

| TIC | P (d) | Sectors confirming (local search, depth ppm) | Simulated verdict |
|---|---|---|---|
| 14226699 | 0.3499 | 42 (1470), 43 (1643), 44 (1146), 70 (1269), 71 (1467) | transit wins; odd/even 1417/1121 |
| 257218673 | 0.2775 | 42 (1619), 43 (1672), 70 (1736) | transit≈EB2P tie, odd/even equal |
| 346539090 | 0.4747 | 42 (11458), 70 (16037), 71 (16115) | tie, odd/even ~equal |
| 435880578 | 0.9694 | 43 (5431), 44 (5034), 70 (6881), 71 (6765) | **transit chi² clear win** (3917 vs sine 5257) |
| 467783290 | 0.7295 | 44 (1719), 70 (1732), 71 (1594) | transit wins; odd/even 1714/1749 |

The sixth (257558789) has no other-sector TESS coverage at all — neither
confirmable nor refutable from TESS data. All five confirmed candidates are
forward-simulated into a quiet host and recovered by the USP branch
(`scripts/v13_simulate.py`), and appear in the 3D viewer on the site page.
Remaining risks before any submission claim: centroid tests in the other
sectors, Gaia-neighbour dilution at the combined ephemeris, and T8-scale
null calibration. Sectors 59–62 screens are complete (similar EB-dominated
hit spectra); 63/64/69 were running at time of writing.

## 8. All-sector screens complete: 133 vetted → 54 centroid-clean → 5 clean fits

Screens for sectors 59–64 and 69 completed (92,927 stars total with S70).
Pooled xref (S≥8, clean depth): 10,798 rows, 830 period-match a
TOI/CTOI/pscomppars object — including **35 unique known USP TOIs**
(P<0.5 d) recovered by the USP branch across the sectors, a population the
registered grid cannot represent at all.

Unmatched hits (S≥11, depth<2%, duration off grid edge): 1,733 rows /
1,314 unique TICs. Full vetting pass (`v13_vet_screen.py`): **133 pass**
all filters. Of those, 42 are Prša+2022 EB-catalogue members and 1 is
Kostov+2025 — excluded. Difference-image centroid tests
(`v13_centroid_pass.py`, MAST TPFs): **54 pass** cleanly. Of the 54,
**16 repeat at the same period in ≥2 screened sectors**.

Joint ephemeris fits for the 16 (`v13_ephemeris.py`, packets in
`docs/candidates_v13/`): the honest split is **5 clean non-grazing fits**
(79803249: P=0.4398 d, 346 ppm, ~2.6 R⊕; 386161311: 0.9574 d, b=0.17;
131743355: 0.9369 d, b=0.39; 80711765: 0.3231 d, b=0.56; 159332859:
0.8963 d, b=0.63), **~10 grazing/degenerate fits** (b≈0.9–0.99, a/R\* at
the bound — EB-suspect, packets flag them), **1 failed fit**
(370881475, chi2red=29) and **1 bounds failure** (180540045). Combined
with the 5 sector-70 candidates of §7, the submission-ready clean set is
the 4 non-grazing S70 candidates plus these 5 (packets for all 15 fitted;
grazing ones carry explicit EB-suspect flags).

## 9. Gaia DR4 cross-reference + alias audit (corrections to §7–8)

Gaia DR4 (released 2026-12-02) tables downloaded via TAP:
`gaiadr4.vari_planetary_transit` (1,007 events) and
`gaiadr4.gaia_exoplanet_candidates` (9,595). `scripts/v13_gaia4_xref.py`
cross-matches both directions by position (2″ cones on `gaiadr4.gaia_source`).

- **Priority candidates:** 57 TICs position-matched to Gaia DR4 source_ids;
  only 2 appear in the Gaia candidate catalogue (229400092 = HAT-P-59 b,
  448744179 = TOI-3073.01), both at alias periods (see below).
- **Reverse:** 185 of 963 Gaia transit systems position-match TICs in our
  searched subset; 36 screen rows match a Gaia transit period at harmonics
  {1,2,3} — after an integer-ratio (1–6) audit against TOI/pscomppars at
  *either* period, **exactly one** clean joint detection remains:
  TIC 369988687 (Gaia P=1.2031 d, ours 0.6015 d = Gaia/2, S=68). Deep vetting
  resolves it as a **known Prša EB at P=2.406 d** (primary 11,524 ppm,
  secondary 2,617 ppm at phase 0.5; Gaia candidate Gaia-TROI-01104 is marked
  REJECTED). Correctly rejected by both pipelines.
- **Alias audit (root-cause fix):** signals with true P≈3–5 d fold into the
  <1 d USP grid at exactly P/5. My xref harmonic set stopped at 3, so
  **20 of the 54 centroid-pass candidates are known TOI/pscomppars planets
  at P/5 aliases** — including section-7 candidate 467783290 (TOI-3753.01)
  and section-8 clean-fit 159332859 (TOI-2574.01). Those packets are now
  annotated as known recoveries; `xref.HARMONICS` extended to 6.
  Clean remaining: **34 centroid-pass**, **12 of the multi-sector 16**, and
  **4 of the S70 five**. No candidate is submitted on the basis of the
  pre-audit lists.

Submission state: packets for the clean set are public in this repo and on
the site page (candidate table below in §10). Formal community submission
(Planet Hunters TESS Talk) requires the account holder to post — drafts are
paste-ready in each packet. ExoFOP CTOI upload additionally requires a
published paper first (current ExoFOP policy, verified 2026-12-13).
