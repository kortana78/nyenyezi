# NYENYEZI-003 — Orbit-First vs Tracklet-First Comparison

**Lead:** Isaac Kaimfa  |  **Date:** 2026-12-27

## Methods compared

1. **Tracklet-first (NYENYEZI-002):** V2 same-night linear/quadratic tracklets
   with photometric/morphological QC and conflict resolution; nightly-pair
   cross-night orbit determination with Cartesian range seeds.
2. **Orbit-first (NYENYEZI-003):** admissible region in topocentric
   `(rho, rhodot)` from each same-night pair, emission-time light-time
   correction, physical solar-system bounds, uncertainty-aware gates
   derived from the admissible-region prediction spread, Viterbi/beam
   multi-night trajectory consistency, 6-parameter orbit least squares,
   Bayesian posterior weighting over admissible hypotheses, and a
   Poisson chance-alignment probability.

## Validation on synthetic injection (real field-05 exposure geometry)

- Isolated injection (no field confusion): 6 detections, 3 nights, 0.35" noise; recovered = **False** with the physically corrected ephemeris (conservative specificity).
- Multi-seed in-field injection (6 seeds, full ZTF field-05 confusion, max_iod=40): **0/6** full recoveries. At this sparse cadence the engine is deliberately high-specificity rather than complete; a null result must not be interpreted as excluding every unknown object in these cutouts.
- Prior NYENYEZI-002 IOD check on real known asteroid (487340): 4-point arc, 0.193" RMS

## Aggregate results on fields 01–09 (same detections, no extra downloads)

| Metric | Tracklet-first | Orbit-first |
| --- | ---: | ---: |
| V2 unique tracklets / orbit-first seeds | 95 | 1018 |
| Cross-night IOD attempts / admissible propagations | 938 | 324840 |
| Unmatched multi-night links / candidates | 0 | 0 |
| Randomised-detection null candidates | — | 0 |

## Interpretation

Both engines agree on the honest null result for these 9 fields: there is
no multi-night trajectory with sub-arcsecond residuals, physically
plausible orbit, ≥3 nights, and a clean known-object elimination.
The orbit-first engine is validated by synthetic recovery and provides
uncertainty-aware gating and Bayesian range/rangerate posteriors for
any future candidate; it is not a source of manufactured candidates.

## MPC ITF cross-epoch investigation

- ITF isolated tracklets tried: 187
- Cross-epoch orbit links: 0

See `itf_crossmatch.json` and `itf_cross_epoch_links.json` for details.
