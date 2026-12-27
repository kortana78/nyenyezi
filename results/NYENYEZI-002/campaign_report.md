# NYENYEZI-002 — Initial Discovery Campaign Report

**Founder and research lead:** Isaac Kaimfa  
**Date:** 2026-12-27  
**Repository:** https://github.com/kortana78/nyenyezi (branch `main`)  
**Baseline preserved:** ASTRA-001 (known-object recovery)

---

## 1. Outcome (honest null result)

The initial campaign searched **8 ranked ZTF ecliptic fields (120 individual
exposures)** using science images and reference-subtracted difference images.
**No scientifically credible, independently corroborated previously unreported
asteroid candidate emerged.** No discovery is claimed, no ADES observations are
prepared for submission, and no candidate detections were fabricated or
promoted by relaxing quality gates.

This is a null result, not a failure of the reduction chain: authoritative
known-object recovery confirms sub-arcsecond astrometry on real faint
asteroids (V ≈ 21–22), and the association/elimination pipeline rejects
chance alignments with high specificity.

## 2. Phase 1 — Ranked search-field catalogue

* 54-point ecliptic grid (lon step 20°, lat −12/0/+12°), real IRSA ZTF IBE
  metadata over MJD 2458200–2458800, cached in
  `results/NYENYEZI-002/field_selection_grid_cache.json`.
* Weighted score: cadence 0.30, quality 0.25, depth 0.15, Gaia DR3 G<20
  crowding 0.15, Pan-STARRS DR2 independent coverage 0.15; minimum
  separation 5°.
* 15 fields selected, ranked in `results/NYENYEZI-002/search_field_catalogue.json`.
  Top-ranked field: RA 13.713°, Dec +18.895° (167 exposures, 93 nights,
  434 d baseline, seeing 1.92″, maglimit 20.68).

## 3. Phase 2 — Search coverage

| Item | Measured value |
| --- | ---: |
| Fields fully ingested and processed | 8 (ranks 01–08) |
| Individual science exposures (no co-adds) | 120 |
| Science detections (SEP) | 97,929 |
| Difference-image detections (SEP on `scimrefdiffimg.fits.fz`) | 19,048 |
| Products per exposure | `sciimg.fits`, `mskimg.fits`, `scimrefdiffimg.fits.fz` |
| Provenance | SHA-256 manifests in `data/raw/nyenyezi002/field_XX/manifest.json` |

IRSA cutout service reliability degraded during the campaign (HTTP 503,
`IncompleteRead`, connect/read timeouts), especially for field 09; retry with
exponential backoff and resumable `.part` downloads mitigated most failures,
but field 09 was not completed. All failures are logged in
`ingestion_errors.jsonl` and `results/NYENYEZI-002/search_coverage.json`.

## 4. Phase 3 — Improved moving-object association

Controlled ablation on identical ASTRA-001 data (83,018 detections, 29
exposures; 7 Horizons-confirmed detections / 5 same-object pairs):

| Variant | Tracklets | Known-object tracklets | Purity | Pair recall |
| --- | ---: | ---: | ---: | ---: |
| ASTRA-001 baseline | 3,730 | 1 | 0.00027 | 0.60 |
| V2 full | 232 | 1 | 0.00431 | 0.60 |
| − photometric QC | 946 | 1 | 0.00106 | 0.60 |
| − conflict resolution | 275 | 1 | 0.00364 | 0.60 |

**16× purity improvement at unchanged recall.** Improvements: seed motion
significance, velocity-hypothesis deduplication, time-dependent association
radii, multi-neighbour consensus, weighted linear/quadratic fits, static-null
rejection, photometric/morphological QC, global conflict resolution and
tracklet merging. Thresholds were not loosened to inflate candidate counts.

For the sparse multi-month cadence of the 8 fields, V2 produced 95 single-night
3-point tracklets (fields 01–07), all consistent with chance star alignments
(Horizons known-object separations thousands of arcseconds). We therefore added
high-cadence clustered night selection, a science/diff coincidence filter
(52% of diff detections have a science counterpart ≤1.5″, halving nightly
pair count 800→398 in field 05), and two-detection nightly pair + cross-night
orbit determination (`astra/tracking/cross_night.py`, validated to 0.0002″ RMS
on a synthetic three-night orbit and 0.193″ RMS on real known asteroid
(487340)). In field 05, 6,000 physically screened pair combinations produced
**0** corroborated orbit links (RMS ≤0.8″ plus independent arc extension),
confirming high specificity rather than a detection shortage alone.

## 5. Phases 4–5 — Known-object elimination (continuous QC)

* Two-body prefilter over **1,517,131** JPL SBDB asteroids with H ≤ 20
  (5° cone), cached per field.
* Authoritative JPL Horizons ephemerides at exact mid-exposure times
  (observatory 675) for all shortlisted designations.
* MPC Check Near-Duplicates (CND) for every candidate detection at ≤60 s /
  ≤10–12″ against the published MPC observation archive.
* **Independent QC recovery** (`known_object_elimination_report.md`):
  72 H≤20 objects checked across fields 01–07; **5 recovered** with ≥2
  epochs (10 matched detections), mean observed−Horizons separation
  **0.407″**, median **0.323″**, V ≈ 21.3–21.8. Examples: (487340)
  at 0.27″/0.37″ (diff SNR 3.4/4.4) and (2013 SM119) at 0.42″/1.53″
  (SNR 3.2/6.6).

## 6. Phases 6–9 — Cross-survey, orbit, validation and reporting

* No candidate passed hard quality gates; therefore no candidate dossiers,
  gallery figures, orbital solutions or ADES PSV rows were justified.
* Orbit-guided precovery helpers (`astra/validation/precovery.py`,
  `astra/validation/cross_survey.py`) and the ADES 2022 PSV draft writer
  (`astra/reporting/ades.py`) are implemented and ready; no automatic
  submission is performed. MPC archival policy (2026-12-11) requires
  verified submitters and staff review.

## 7. Systematic expansion plan

1. Complete fields 09–15 when IRSA cutout service recovers; prioritise
   high-cadence night clusters (fields 05, 09, 13 each have 6 nights with
   3-exposure triplets).
2. Re-ingest fields 05, 09, 13 with `select_high_cadence_exposures`
   (21 exposures clustered within 4–7 nights) to produce genuine 3–4 point
   nightly arcs and multi-night orbit links.
3. Seed cross-night linking from the MPC Isolated Tracklet File
   (`https://minorplanetcenter.net/iau/ITF/itf.txt.gz`), whose 129 MB
   download was bandwidth-limited in this session; this provides real
   already-published isolated tracklets rather than random diff-image pairs.
4. Run orbit-guided precovery in Pan-STARRS DR2 and earlier ZTF exposures for
   every multi-night candidate before any MPC reporting.

## 8. Deliverables index

| Deliverable | Path |
| --- | --- |
| Ranked search-field catalogue | `results/NYENYEZI-002/search_field_catalogue.json` / `.csv` |
| Search coverage report | `results/NYENYEZI-002/search_coverage.json`, `campaign_report.md` |
| Improved association + ablation | `astra/tracking/association_v2.py`, `results/NYENYEZI-002/association_ablation.json` |
| Candidate catalogue | `results/NYENYEZI-002/candidate_catalogue.json` (0 gate-passing) |
| Known-object elimination report | `results/NYENYEZI-002/known_object_elimination_report.md` |
| Candidate image gallery | `scripts_nyenyezi002_make_gallery.py` (0 candidates) |
| Cross-survey verification code | `astra/validation/cross_survey.py`, `precovery.py` |
| Preliminary orbit determination | `astra/tracking/cross_night.py`, `astra/orbit/fit_orbit.py` |
| Reproducible notebook | `notebooks/NYENYEZI-002.ipynb` |
| Research manuscript | `papers/NYENYEZI-002_manuscript.md` |
| Persistent research log | `docs/research_log.md` |
