# Research synthesis 2026-12-13: literature × Astrolab cross-reference

Compiled from five parallel literature reviews (long-period stitching; USP +
pulsations; TLS/ML vetting; calibration + catalogues; second planets +
systematics), each retrieving primary sources. Uncertain claims are flagged
⚠ in the source reports; headline numbers below carry their conditions.

## Cross-reference matrix

| # | Technique (literature state) | Astrolab today | Gap | Priority |
|---|---|---|---|---|
| 1 | **Multi-sector stitched BLS over consecutive runs / CVZ**, Pmax = longest-run/2 (QLP stitch-then-search; SPOC consecutive; COUNTESS 2026, GERBLS) | Per-sector jobs only; Pmax = baseline/2, ≥3 transits ⇒ effective ~9 d | No run-based stitching; long-P/SNR stacking unused | High (v1.3 Track A) |
| 2 | **Duo/mono-transit event catalogue + pairing + coverage-based alias rejection + MonoTools-lite density ranking** (Hawthorn+2024: 9,718 pairs → 85 candidates; Bass & Fabrycky+2025 Farey alias search; Osborn+2022 MonoTools) | Nothing: ≥3-transit vetting discards the population; Rødel+2024 predicts ~400 P>25 d planets in Y1+Y3 SPOC data, ~half mono | Entire Track B missing; never emit single P for a duo | High (v1.3 Track B) |
| 3 | **USP branch**: Pmin≈0.18–0.2 d, native 2-min, frequency-uniform grid, density-informed durations {0.5–2}×T14,max(ρ⋆) (Kunimoto+2023 GPU-QLP; Giacalone & Dressing+2024) | Pmin=0.5 d, durations 1–6 h, 10-min binning — three hard cuts exclude TOI-6255 b (0.238 d), TOI-6324 b (0.279 d), TOI-1444 b (0.47 d) | USP branch absent | **Highest certainty of gain** (hard-cut removal) |
| 4 | **Pulsation handling**: transit-masked pass-2 prewhitening, candidate comb guard, BIC sine-vs-box guard (Hey+2021: ~7% transits eaten even guarded); γ Dor/rotation via short-window/GP fork, never sine-subtraction <5 c/d (νance/Garcia+2024; Vach+2024) | >5 c/d prewhiten + comb guard vs fixed comb; 0.75 d biweight only | No transit-masked refit, no γ Dor/rotator fork; 0.75 d window matched to 6 h, not USP durations | High, with #3 |
| 5 | **Iterative second-planet search**: re-fit signal 1, mask ±1–2 T14, re-BLS ≤3–7 iterations, rising per-rank gates, harmonic dedup (Kunimoto+2023; Hussain & Kunimoto+2025: 8 new multis/~5,300 TOI hosts; SPOC DV subtraction model) | One best peak stored per star-sector; 100% of rank-2 planets discarded | No rank≥2 rows, no mask-width validation | High |
| 6 | **Ensemble systematics**: stratified period-excess z + **epoch clustering** at gap edges/dumps + strata support; CBV cotrending with MAP shrinkage only if needed (Kunimoto+2023 pileups at 13.7 d aliases; Coughlin+2014 period+epoch matching) | Binary `common_period` flag (0.5% period tol, pooled); dump-epoch removal + 0.3 d gap trim per transit | No epoch/stratification/rescue logic; period-only veto would kill TOI-5624.01 (13.729 d) and HIP 29442 (13.631/6.430 d) | High, cheap |
| 7 | **TLS supplementary track**, own nulls, pinned version/backend, own density priors (Hippke & Heller+2019: 93% vs 76% white-noise only ⚠ no TESS field benchmark) | astropy BLS only | No TLS; field gain unproven either way | Medium — pilot with pre-registered adoption gate |
| 8 | **ML vetting** (Astronet-Triage-v2, ExoMiner++, NotPlaNET): ranking only; DTARPS train→field collapse 92.5%→64% recall; ExoMiner++ rejects 28% of PC-TOIs at default threshold; no cross-sector/camera calibration published ⚠ | Rule-based flags only (correct philosophy) | Optional pinned-model *ranking* of already-passed candidates; never a gate | Low/optional |
| 9 | **Rule-based modern vetting reference**: LEO-Vetter (Kunimoto+2025) test definitions, thresholds recalibrated locally | `vet_final` + `deepvet` suites overlap heavily | Missing-definition audit only (e.g. strongest-event-away logic) | Medium, cheap |
| 10 | **Probabilistic validation**: vespa retired by authors (Morton+2023) — do not adopt; TRICERATOPS finalists-only with R⋆ sensitivity sweeps (Giacalone+2021; TRICERATOPS+ 2025) | None | Post-hoc finalist tool only | Low |
| 11 | **Calibration**: empirical null maxima (inverted **and** scrambled co-primary) + tail model cross-checks (GEV vs GPD, u-scan) + sector/camera stratification + injection completeness near threshold (Thompson+2018 DR25; Bryson+2020; Gondhalekar+2023 warns GEV-FAP fragile under correlated noise ⚠) | S\* from GPD tail of vetted inverted maxima, scramble secondary, pooled, star-bootstrap CI | Scramble co-primary, GEV cross-check, stratification, injection completeness/vetting-pass rates | **Required before any v1.3 claim** |
| 12 | **Catalogue cross-referencing**: match order TOI→pscomppars→cone→EB (Kostov+2025 first)→Gaia NSS/DR4→PHT; harmonics {⅓,½,1,2,3} + epoch-phase consistency; hash/version freezes, weekly TOI re-query ⚠ (ExoFOP now requires *published* candidates) | `catalogs.crossmatch` (single-star), `deepvet` EB/Gaia, `known_planets` recovery — fragmented | **Now built**: `exosearch/xref.py` (batch, harmonics + epoch phase + plateau tolerance + provenance). Remaining: Kostov + Gaia DR4 (released 2 Dec 2026) ingest, snapshot/diff protocol | High, mostly done |

## Calibration verdict (from report 4)

Our architecture (per-star null maxima + tail model + star-level bootstrap +
frozen holdout) is more defensible than copying Kepler's Gaussian 7.1σ, and
Kunimoto+2023 validates inverted TESS nulls. Three changes matter most:
scrambled nulls co-primary (inversion is blind to drop-like systematics),
GEV cross-check + u-sensitivity for the tail, sector/camera stratification.
Plus the missing other half: injection-measured completeness and
vetting-pass fractions near S\* (reliability collapses near threshold —
Bryson+2020).

## Catalogue & submission funnel (2026 rules)

- **TIC v8.2 is terminal** (freeze it); stellar params supplement from Gaia.
- **Gaia DR4** (2 Dec 2026) added an exoplanet candidate catalogue — ingest
  once, watch known-issues monthly early on ⚠.
- **EB order**: Kostov+2025 (10,001 EBs, S1–82 FFI) → Prša+2022 (2-min) →
  Kirk+2016 (Kepler field).
- **ExoFOP policy change**: only *published* candidates (peer-reviewed, or
  RNAAS citing previously peer-reviewed methodology); ≥2 of {P, epoch, depth}
  to create, all four incl. duration for cTOI consideration; period-alias
  duplicates attach to the existing object. Funnel: Talk (Planet Hunters
  TESS) → science-team vetting → methods-backed RNAAS → upload request →
  upload with uncertainties. The binding constraint is now publishable
  vetting methodology, not detection.

## What not to do

- Do not patch the registered v1.2 search for any of the above — every item
  is a new registration (v1.3) with its own nulls, injections, and holdout.
- Do not use ML scores, vespa, or imported thresholds (TLS SDE=7, LEO-Vetter
  M-dwarf numbers) as gates anywhere in the accept/reject path.
- Do not emit a single period for a duo-transit unless all other aliases are
  sensitivity-tested and rejected (Bass & Fabrycky: most P>500 d catalogue
  values are unconstrained ΔT upper limits).
- Do not blanket-veto 13.7 d-alias periods (real planets live there).

## Key references (full citations in subagent reports on file)

Kunimoto+2023 (RNAAS 7,7 + 7,28) · Hussain & Kunimoto+2025 (AJ 169,91) ·
Turtelboom+2025 (AJ 170,3) · Hawthorn+2024 (MNRAS 528,1841) · Bass &
Fabrycky+2025 (AJ 169,299) · Osborn+2022 (A&A 664,A156, MonoTools) ·
Hotnisky+2026 COUNTESS (arXiv:2606.13789) · Rødel+2024 (MNRAS 529,715) ·
Hippke & Heller+2019 (A&A 623,A39) · Hey+2021 (AJ 162,204) · Garcia+2024
νance (AJ 167,284) · Vach+2024 (AJ, arXiv:2403.03261) · Thompson+2018
(DR25) · Bryson+2020 · Gondhalekar+2023 · Kunimoto+2025 LEO-Vetter ·
Melton+2024 DTARPS · Giacalone+2021 TRICERATOPS · Morton+2023 (retire
vespa) · Kostov+2025 (ApJS 279,50) · Coughlin+2014 · Guerrero+2021.
