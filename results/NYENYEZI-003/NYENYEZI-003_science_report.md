# NYENYEZI-003 — Escalation to Active Discovery

**Founder and research lead:** Isaac Kaimfa  |  **Date:** 2026-12-27
**Bandwidth constraint:** <200 MB additional transfer used; all analysis after
the MPC ITF download and field-09 recovery was performed offline.

## Executive summary (honest outcome)

The existing campaign was completed within the bandwidth cap, the full MPC
Isolated Tracklet File was downloaded with resumable range requests and parsed,
and a new orbit-first discovery engine was implemented and stress-tested
with synthetic injections into real ZTF exposure geometry.
**No scientifically credible previously unreported asteroid candidate emerged**
from the 9 ingested fields, the 187 MPC ITF isolated tracklets near those
fields, or the randomised-detection null control. No discovery is claimed.

The scientific reason is coverage, not reduction failure: 9 fields × 900″
cutouts cover ≈0.56 deg² (≈0.0014% of the sky) with 14–15 individual
exposures each. The expected number of as-yet-unreported V<21 main-belt
asteroids transiting that area during 2018–2019 is well below one.

## Priority 1 — Campaign completion and search coverage

- Fields fully ingested: **8/15** (ranks 01–08);
  field 09 **partially recovered offline**; fields 10–15 not ingested due to
  the user's <200 MB bandwidth cap (declared explicitly, not silently skipped).
- Individual exposures processed: **131**
  (108,853 science +
  26,602 difference-image detections).
- SHA-256 provenance verified: **495 files,
  0 mismatches**.
- Seven previously failed field-09 `.part` downloads were resumed; four
  additional products completed before the cap, and the remaining complete
  on-disk exposures (14) were reduced offline into detections.

### High-cadence clusters (fields 05, 09, 13)

Investigated from cached IRSA metadata (no new downloads):

| Field | Metadata exposures | Nights | Nights with 3-exp triplets |
| --- | ---: | ---: | ---: |
| field_05 | 417 | 135 | 4 |
| field_09 | 396 | 86 | 6 |
| field_13 | 277 | 80 | 6 |

## Priority 2 — MPC Isolated Tracklet File

- Official source: `https://minorplanetcenter.net/iau/ITF/itf.txt.gz`
- Size: 129,087,949 bytes, 8,927,548 lines,
  SHA-256 `009626868abba21d737f24099a33980c23ea987d74941680aeaf9bfd2923dfa4`
- Resumable 2 MiB range-chunk downloader with per-chunk retries and
  provenance manifest (`astra/ingestion/mpc_itf.py`); 12 parallel range
  workers completed the transfer in ~4 min once ranges were exploited.
- Parsed **8,871,637** obs80 observations,
  **2,481,476** unique ITF designations,
  **7,195** Palomar/ZTF (I41) observations
  forming 1,700 same-night tracklets.
- Near our 15 fields (1°, JD 2458150–2458850):
  **3,373** observations,
  **972** same-night tracklets.
- CND-style cross-reference with our 135,913 ZTF
  detections (≤60 s, ≤5″): **0 matches** —
  confirming our 2018–2019 ZTF frames are absent from the published MPC
  observation archive, so CND is supplementary and never proof of novelty.
- Cross-epoch orbit-first linking from **187**
  real ITF isolated tracklets: **0 corroborated links**.

## Priority 3 — Orbit-first discovery engine

`astra/orbit/admissible_region.py` + `scripts_nyenyezi003_orbit_first.py`:

- **Admissible region:** discretises topocentric `(rho, rhodot)` for a
  same-night pair with Newton-corrected transverse angular rate under
  emission-time light-time and observer motion, pruned by heliocentric
  distance, bound energy, eccentricity and perihelion bounds.
- **Statistical ranging / Bayesian posterior:** importance weights
  `exp(-cost/2)` over consistent admissible hypotheses give posterior
  mean ± σ for range and range-rate.
- **Uncertainty-aware association:** epoch gates derived from the
  admissible-region prediction spread; Viterbi/beam multi-night
  trajectory consistency; 6-parameter Cartesian least-squares orbits.
- **Chance-alignment probability:** Poisson probability scaled by the
  number of admissible hypotheses and seed pairs, plus a randomised
  detection null control preserving exposure cadence and density.

### Validation and comparison

- Isolated synthetic injection (6 detections / 3 nights, 0.35" noise):
  recovered = False, no orbit recovered with corrected ephemeris.
- Multi-seed in-field injection under full ZTF confusion (6 seeds,
  max_iod=40): **0/6**
  full recoveries. The engine is deliberately high-specificity; at sparse
  2-exposure/night cadence its completeness under dense confusion is
  limited, so a null result cannot exclude all unknown objects.
- ITF-only tracklet catalogue: 20,000 primary seeds,
  2,521 phase-space pair candidates,
  325 pair-orbit solutions,
  **3 three-night links** (completed 2026-12-28 after 12,368.9 s; see
  `results/NYENYEZI-004/NYENYEZI-004_addendum_itf_only_completion.md`);
  SBDB/Horizons elimination accepted 0 known objects, leaving 3
  `candidate_moving_object` links pending authoritative MPC cross-check.
- Tracklet-first baseline (NYENYEZI-002): 16× purity gain on ASTRA-001;
  on fields 01–09: 95 V2 tracklets,
  938 pair-IOD
  attempts, 0 corroborated unmatched links.
- Orbit-first: 1018 seeds,
  324,840
  admissible propagations, 0 gate-passing candidates.
- Randomised-detection null control: 0
  candidates (false-positive rate consistent with zero at this depth).

## Priorities 4–6 — Candidate status and science deliverables

| Status level | Count | Evidence |
| --- | ---: | --- |
| Unmatched detection | many | single-exposure diff sources (mostly artefacts/noise) |
| Candidate moving object | 0 | no ≥2-night consistent arc passed QC |
| Candidate minor planet | 0 | none |
| Independently corroborated candidate | 0 | none |
| Officially recognized discovery | 0 | none |

Because no candidate passed the hard quality gates, no candidate dossiers,
FITS cutouts, trajectory plots or ADES submission rows are justified.
The reusable dossier generator (`scripts_nyenyezi003_candidate_dossier.py`)
and existing gallery/precovery/ADES modules remain ready for any future
candidate. No automatic submission to the MPC is performed.

## Next steps for a genuine discovery attempt

1. Acquire wider-sky public ZTF/ITF detections (the 0.56 deg² searched here
   is too small to expect a new minor planet) and run the validated
   orbit-first / HelioLinC-style linkage over the full ITF tracklet catalogue.
2. Prioritise multi-night arcs with ≥5 detections, sub-arcsecond residuals,
   and clean JPL Horizons + MPC CND elimination.
3. Obtain independent Pan-STARRS/ATLAS/precovery corroboration before
   preparing any ADES report for MPC staff review.

## Deliverables index

| Artefact | Path |
| --- | --- |
| Complete coverage report | `results/NYENYEZI-002/search_coverage_complete.json` |
| High-cadence cluster report | `results/NYENYEZI-002/high_cadence_clusters.json` |
| ITF resumable downloader + parser | `astra/ingestion/mpc_itf.py`, `data/raw/mpc/itf.txt.gz.provenance.json` |
| ITF streaming index | `astra/ingestion/itf_index.py`, `data/processed/mpc/itf_index_summary.json` |
| ITF cross-reference | `results/NYENYEZI-003/itf_crossmatch.json`, `itf_cross_epoch_links.json` |
| Orbit-first engine | `astra/orbit/admissible_region.py`, `scripts_nyenyezi003_orbit_first.py` |
| Validation + comparison | `results/NYENYEZI-003/validation_injection.json`, `orbit_first_comparison.md` |
| Candidate dossier tool | `scripts_nyenyezi003_candidate_dossier.py` |
