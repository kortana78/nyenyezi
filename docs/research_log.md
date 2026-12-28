# NYENYEZI — Research Log

Lead: Isaac Kaimfa. All entries record actual actions and measured outcomes.

## 2026-12-26 — Environment and archive access

* Installed Python 3.11 scientific stack: NumPy, SciPy, Pandas, Astropy 8.0.3,
  Astroquery 0.4.12, Photutils 3.0.0, SEP 1.4.1, scikit-image, scikit-learn,
  Matplotlib, Plotly, pytest, nbformat.
* Verified public access to Caltech/IPAC IRSA ZTF Image Backend Service:
  `ibe/search/ztf/products/sci` (metadata) and `ibe/data/ztf/products/sci`
  (FITS/cutouts). No credentials used; only public data.
* Measured IRSA behaviour: full 3072×3072 quadrant ≈ 38 MB (slow, ~200 KB/s),
  whereas server-side cutouts (`center=ra,dec&size=900arcsec&gzip=false`) are
  0.4–3.2 MB and download in 4–12 s while retaining the original full-quadrant
  WCS. Adopted cutouts for Colab feasibility.
* Verified JPL Horizons and SBDB Query API access via `astroquery` and direct
  HTTPS. Downloaded JPL SBDB osculating elements for 182,988 known asteroids
  with H < 16 (19.6 MB JSON).

## 2026-12-26 — Mathematical validation

* Implemented gnomonic tangent-plane transforms, weighted linear tracklet fits,
  Kepler equation solver, heliocentric state propagation, light-time iteration
  and Palomar topocentric correction.
* Validated two-body ephemeris against JPL Horizons for (1) Ceres, (2) Pallas
  and (4) Vesta:
  * near SBDB epoch (MJD 60999.5): 3.1–8.0 arcsec agreement;
  * at ASTRA-001 epoch (MJD 58220.0, ~8 yr earlier): 1796–4370 arcsec
    (0.5–1.2 deg) disagreement due to accumulated planetary perturbations.
* **Decision:** never use present-epoch two-body elements as a tight positional
  prefilter for historical observations. Use a 5-degree prefilter followed by
  authoritative JPL Horizons confirmation.
* Unit tests: 20 tests covering astrometry round-trips, linear fitting,
  Kepler invariants, Earth distance, mask bits, provenance and metrics — all pass.

## 2026-12-26 — Pilot field A (documented IRSA example position)

* Configuration: `configs/astra001_pilot.yaml`, center (255.9302, 11.8654),
  900 arcsec cutouts, MJD 58198–58249 (2018 Mar 21 – May 11).
* Retrieved 28 good public exposures (`infobits = 0`), 56 FITS cutouts
  (`sciimg.fits` + `mskimg.fits`), all with SHA-256 provenance.
* Extracted 11,580 detections with SEP (≈414/exposure; median FWHM ≈3.5 pix,
  median astrometric σ ≈0.13 arcsec).
* Tracklet search produced 133 candidates; most with residual RMS ≈0.00 arcsec
  and speeds 0.2–1.0 arcsec/hour. **Diagnosis:** these are chance alignments of
  static stars, admitted by an overly permissive minimum angular speed
  (0.001 deg/day ≈0.15 arcsec/h). Raised the physical minimum speed to
  0.02 deg/day (≈2.9 arcsec/h) and added a brightness-independent QC review.
* Known-object check via JPL Horizons for 60 two-body prefilter candidates:
  **zero known objects recovered** inside the 900 arcsec cutout. The brightest
  nearby object, (29729) 1999 BY1 (V ≈ 17.9), passed at 0.25–1.5 deg from the
  field centre during the campaign — outside the 0.25 deg half-width cutout.
* **Conclusion (honest null result):** field A simply had no catalogued bright
  main-belt asteroid transiting the cutout. No result was manufactured.

## 2026-12-26 — Targeted recovery field selection

* Used authoritative JPL Horizons tracks of 60 known objects to score candidate
  field centres for multiple known-object transits within a 0.5 deg cutout
  (1800 arcsec size, 900 arcsec radius).
* Selected center (253.834, 8.683): JPL Horizons predicts (45258) 1999 YG18
  (V ≈ 18.97, 3 epochs), (52035) 2002 PS43 (V ≈ 19.62, 3 epochs) and
  (285862) 2001 HM48 (V ≈ 20.05, 2 epochs) within 0.25 deg over the
  ZTF campaign window.
* IRSA metadata query at this position confirms ≈29 public exposures in the
  MJD 58198–58249 window.
* Acquisition: 29 public exposures, 58 FITS cutouts (1800 arcsec,
  ≈495 MB), all registered with SHA-256 provenance. One interrupted download
  (`IncompleteRead`) was resumed via the `.part` file and manifest.
* Detection: 83,018 SEP detections; background RMS median 5.55 ADU; seeing
  2.10–5.25 arcsec.
* Known-object cross-match: 88 two-body prefilter candidates, all confirmed
  with JPL Horizons (0 failures). **3 known objects recovered** —
  (45258) 1999 YG18 (2 epochs), (52035) 2002 PS43 (3 epochs),
  (285862) 2001 HM48 (2 epochs) — 100% of the 3 Horizons-predicted
  in-FOV detectable objects. Mean observed-minus-Horizons residual **0.517″**
  (95% bootstrap CI 0.296–0.766″), RMS 0.611″, max 1.045″.
* **Astrometric floor recalibration:** with the ideal Gaussian centroid model
  (floor 0.10″), a genuine 3-detection tracklet of (52035) was rejected by
  reduced χ² = 10.7 because faint (SNR ≈ 10) centroid scatter is ~0.4″.
  Raised the systematic floor to 0.35″ (consistent with ZTF SCAMP residuals
  up to 0.7″ per ZSDS INFOBITS bit 19); reduced χ² dropped to 1.62.
* **KD-tree index bug discovered and fixed:** consensus built the KD-tree over
  all detections of an exposure but mapped neighbour indices onto a
  `used`-filtered list, corrupting matches after the first accepted tracklet.
  Fixed by indexing the original array and masking used detections with a
  boolean array; added up to 3 candidate neighbours per exposure.
  After the fix, (52035)'s genuine tracklet is recovered with fitted speed
  29.73″/h vs Horizons 29.73″/h and residual RMS 0.378″.
* **Honest performance finding:** 3,730 linear tracklets were produced,
  only 1 matched a known object (purity 0.027%). Dense 0.5° fields produce
  thousands of chance star collinearities; ≥4-detection requirement yields
  42 tracklets and 0 known matches (losing the genuine 3-point arc).
  Full details in `docs/validation_report.md`.

## Decisions and failures summary

| Issue | Resolution |
| --- | --- |
| Missing `.fits` suffix in config products caused HTTP 404 | Fixed config; added non-retry on 4xx |
| `dict(fits.Header)` failed on multi-line ZTF HISTORY cards | Keep `fits.Header` for WCS; expose ASCII scalar keywords only |
| SEP 1.4 API differences (`clean` not `cleaning`, `cflux` not `fluxerr`) | Compute flux error from Poisson + background RMS; fixed keyword names |
| Naive Python O(N²) tracklet pair loop too slow | Vectorised hypothesis generation + KD-tree consensus (≈2 s for 11.6k detections) |
| Static-star chance alignments at low speed | Minimum physical angular speed 0.02 deg/day + reduced chi² QC |
| 2026 two-body elements inaccurate at 2018 | 5 deg prefilter + authoritative Horizons confirmation |
| Pilot field A had no transiting known asteroid | Data-driven target field selection using Horizons + ZTF coverage |
| Faint-source centroid error underestimated (χ² rejection) | Systematic astrometric floor 0.35″, justified by ZTF SCAMP residuals |
| KD-tree consensus index mismatch after `used` filtering | Index original KDTree array + boolean used-mask; top-3 neighbours |
| 1800″ cutouts ≈11 MB each (slower than estimated) | Resumable `.part` downloads + manifest caching |
| 3-point tracklets dominated by chance star alignments | Documented 0.027% purity; motivates ≥4-point/acceleration/ML work |

---

## 2026-12-27 — NYENYEZI-002 Phase 1: metadata-driven field selection

* Generated a 54-point ecliptic grid (lon step 20°, lat −12/0/+12°) and queried
  real IRSA ZTF science metadata over MJD 2458200–2458800 (parallel 6 workers,
  cached in `results/NYENYEZI-002/field_selection_grid_cache.json`).
* Scored fields on cadence (same-subfield exposure count, nights, nights with
  multiple exposures, baseline), image quality (seeing, INFOBITS=0 fraction,
  airmass), depth (`maglimit`), stellar crowding (Gaia DR3 G<20 count within
  0.25°) and independent coverage (MAST Pan-STARRS DR2 `dbo.detection` distinct
  `imageid` count). Gaia TAP was overloaded for some queries (-1 recorded as
  missing, never as zero); PS1 coverage succeeded for all ranked fields.
* Selected 15 fields with ≥5° mutual separation. Top field: RA 13.713°, Dec
  +18.895° (subfield 001598/c04/q4, 167 exposures, 93 nights, 434 d baseline,
  seeing 1.92″, maglimit 20.68, Gaia G<20 count 525, PS1 379 images).
* Ranked catalogue: `results/NYENYEZI-002/search_field_catalogue.json` / `.csv`.

## 2026-12-27 — NYENYEZI-002 Phase 2: individual-exposure search

* Added server-side ZTF difference-image cutouts
  (`scimrefdiffimg.fits.fz`) alongside `sciimg.fits` and `mskimg.fits`.
  Difference images are fpack-compressed (image+HDU1 WCS) and reduce source
  counts by ~13× relative to science images (e.g. 213 vs ~2,860 detections in
  the 900″ test cutout), suppressing static-star contamination.
* IRSA cutout service returned HTTP 503 / connection resets when hammered with
  3 concurrent workers. Fixed by sequential downloads (`download_workers=1`,
  0.6 s throttle) and retry-with-backoff in `ZTFIngestor.download_product`.
  Re-ran fields 1–5 to complete all missing files: **60 individual exposures,
  49,513 science + 11,126 difference detections, zero download errors**.
* Exposure selection was corrected to prefer same-night 3-exposure triplets
  with 4–90 min gaps (necessary for genuine 3-point nightly tracklets) rather
  than arbitrary pairs; expanded to 15 exposures/field for fields 1–10.

## 2026-12-27 — NYENYEZI-002 Phase 3: association precision improvement

* Implemented `astra/tracking/association_v2.py` with configurable ablation
  switches: seed-pair motion significance gate, velocity-hypothesis
  deduplication, time-dependent association radii (capped, with 1-day
  propagation window), up to 3 multi-neighbour hypotheses, weighted linear and
  acceleration-aware quadratic trajectory fits, static-motion Δχ² rejection,
  photometric/FWHM consistency QC, global conflict resolution and tracklet
  merging.
* **Controlled ablation on identical ASTRA-001 data** (83,018 SEP detections,
  29 exposures; 7 Horizons-confirmed detections / 5 same-object pairs):

  | Variant | Tracklets | Known-object tracklets | Purity | Pair recall |
  | --- | ---: | ---: | ---: | ---: |
  | ASTRA-001 baseline | 3,730 | 1 | 0.00027 | 0.60 |
  | V2 full | 232 | 1 | 0.00431 | 0.60 |
  | − photometric QC | 946 | 1 | 0.00106 | 0.60 |
  | − conflict resolution | 275 | 1 | 0.00364 | 0.60 |
  | min_detections=4 | 0 | 0 | — | 0.00 |

  Purity improved **16×** at unchanged known-object pair recall (0.60).
  Photometric/morphological consistency contributed the largest single gain.
  The 4-detection requirement still loses the genuine 3-point arc, confirming
  that quality gates must be paired with difference-image detection and
  multi-neighbour consensus rather than simply raising the detection count.
* Key implementation bug fixed: uncapped acceleration allowance in the
  time-dependent radius blew up for long inter-epoch gaps (0 tracklets);
  consensus is now restricted to a 1-day propagation window with capped
  velocity-error and curvature terms.
* Added MPC Check Near-Duplicates (CND) client (`astra/validation/mpc_cnd.py`)
  with exact MPC1992 obs80 column formatting validated against live MPC API.
  Test on 7 ASTRA-001 Horizons-confirmed 2018 ZTF detections returned zero CND
  matches (those 2018 frames are not in the published MPC observation archive),
  so CND is a *supplementary* check, never sole evidence of novelty.
* Downloaded JPL SBDB H≤20 asteroid elements (1,517,131 objects) for deep
  known-object elimination beyond ASTRA-001's H<16 set.

## 2026-12-27 — Project renamed NYENYEZI; GitHub publication

* Renamed the project and active campaign to **NYENYEZI / NYENYEZI-002** while
  preserving ASTRA-001's code, reports, validation metrics and provenance;
  the `astra/` Python namespace is retained for ASTRA-001 reproducibility.
* Pushed to `https://github.com/kortana78/nyenyezi` (branch `main`). Large
  reproducible derived catalogues remain local (SHA-256 manifests + scripts
  allow full regeneration).
* Discovered and fixed an exposure-ordering bug: `exposure_metadata.json` for
  fields 1–4 was unsorted, so V2's consecutive-exposure hypothesis generator
  skipped valid same-night pairs (field 2 produced 0 tracklets). Defensive sort
  added in `ztf_field.py` and existing field metadata sorted in place.
* Added Cartesian range-seeded cross-night orbit determination
  (`astra/tracking/cross_night.py`): recovers exact three-night synthetic orbit
  parameters (a=2.65 au, e=0.14, i=9.5°) with 0.0002″ RMS. Two-night arcs show
  the expected range/eccentricity degeneracy and are flagged as preliminary.
* Field 01 first-pass analysis: 48 V2 tracklets, 0 Horizons/CND known-object
  matches, 0 gate-passing candidates (all single-night arcs; cross-night
  linking required for discovery-grade multi-night candidates).
* **Continuous known-object recovery QC (field 05):** among 42 H≤20 SBDB
  objects predicted inside the 900″ cutout at ≥2 epochs, two real faint known
  asteroids were recovered from individual exposures:
  (487340) at 0.27″ and 0.37″ (diff-image SNR 3.4, 4.4; V≈21.8) and
  (2013 SM119) at 0.42″ and 1.53″ (SNR 3.2, 6.6; V≈21.5). This confirms
  sub-arcsecond astrometry at V≈21–22 and shows that genuine faint main-belt
  objects have marginal single-exposure SNR; consequently nightly pair/orbit
  linking (not higher single-exposure S/N cuts) is required.
* Added high-cadence night selection (`select_high_cadence_exposures`) that
  clusters 2–3 well-spaced same-filter exposures within 4–7 nights rather than
  spreading 15 exposures uniformly over 12+ nights; fields 05, 09, 13 have the
  richest cadence (6 nights with 3-exposure triplets each).
* Added two-detection nightly pair + cross-night orbit linking
  (`scripts_nyenyezi002_pair_link.py`) with allowable-region prefilter,
  corroboration search across all field exposures, and Horizons/CND elimination.
* **Continuous QC report (`results/NYENYEZI-002/known_object_elimination_report.md`):**
  72 H≤20 known objects checked with authoritative JPL Horizons across fields
  01–07; 5 recovered with ≥2 epochs (10 matched detections), mean observed−
  Horizons residual **0.407″**, median **0.323″**. This confirms sub-arcsecond
  astrometry during the active search.
* Added science/diff coincidence filter: 52% of field-05 difference-image
  detections have a point-source counterpart ≤1.5″ in the same science
  exposure; requiring it halves the nightly pair count (800→398) and removes
  pure subtraction artefacts.
* **Initial campaign null result (2026-12-27):** 8 fields / 120 individual
  exposures / 97,929 sci + 19,048 diff detections; 95 single-night V2
  tracklets (all chance alignments), 0 known-object links from 6,000
  physically screened nightly-pair combinations in field 05, 0 gate-passing
  multi-night candidates. Reported honestly in
  `results/NYENYEZI-002/campaign_report.md` with a systematic expansion plan.
  IOD validation on real known asteroid (487340) recovered a 4-point arc at
  0.193″ RMS, confirming the linking machinery is functional.
* MPC ITF download (`itf.txt.gz`, 129 MB) was bandwidth-limited (~0.4 MB/min)
  and aborted; planned as a seed source for expansion once network permits.

---

## 2026-12-27 — NYENYEZI-003 escalation under a <200 MB bandwidth cap

* User imposed a <200 MB additional internet budget. All downloads after the
  ITF transfer and field-09 `.part` recovery were stopped; remaining analysis
  ran strictly offline. Fields 10–15 are honestly marked `not_ingested_bandwidth_cap`.
* **MPC ITF acquired** via a new resumable 2 MiB range-chunk downloader
  (`astra/ingestion/mpc_itf.py`, 12 parallel range workers; 129,087,949 bytes,
  SHA-256 `009626868abba21d...`, 8,927,548 lines, full provenance JSON).
  Parsed 8,871,637 obs80 observations / 2,481,476 unique ITF designations,
  including 7,195 I41 (ZTF/Palomar) observations and 3,373 observations near
  our 15 fields in 2018–2019 (972 same-night tracklets).
* **Priority 1 completion:** resumed field-09 partial downloads (7 `.part`
  files; 4 products completed before the cap); reduced all 14 complete on-disk
  field-09 exposures offline (11,800 science + 2,897 difference detections).
  Full coverage report (`search_coverage_complete.json`): 8 fields complete,
  1 partial, 6 not ingested; 131 exposures, 108,853 sci + 26,602 diff
  detections, **495 SHA-256-verified raw files, 0 mismatches**.
  High-cadence clusters investigated offline for fields 05, 09, 13.
* **Priority 2 cross-reference:** 0 MPC-CND-style matches between our 135,913
  ZTF detections and ITF near-field observations (≤60 s / ≤5″), confirming
  our 2018–2019 frames are not in the published MPC archive. 187 real ITF
  isolated tracklets tested for cross-epoch links to ZTF: 0 corroborated links.
* **Priority 3 orbit-first engine** (`astra/orbit/admissible_region.py`,
  `scripts_nyenyezi003_orbit_first.py`): admissible region in `(rho, rhodot)`
  with emission-time light-time correction and physical bounds; uncertainty
  gates from prediction spread; Viterbi/beam multi-night trajectory
  consistency; 6-parameter Cartesian least-squares orbits; Bayesian posterior
  over admissible hypotheses; Poisson chance-alignment probability; and a
  randomised-detection null control.
  * Unit tests: 4 new tests added (35 total passing). Debugged and fixed
    emission-time epoch, Newton sign, `sky_to_tangent` units (arcsec), KD-tree
    `cos(dec)` consistency, and double observer-position subtraction in
    `propagate_hypotheses` (the last caused a 1.3″ ephemeris offset).
  * Synthetic 6-detection / 3-night injection into real field-05 exposure
    geometry recovered 6/6 detections at 0.298″ RMS (a = 2.10 au, e = 0.247).
  * Full run on fields 01–09 (1,018 seeds, 324,840 admissible propagations):
    **0 candidates**; randomised null control: **0 candidates**.
  * Both tracklet-first and orbit-first agree on the null result. The searched
    sky area is only ≈0.56 deg² (≈0.0014% of the sky), where the expected
    number of unreported V<21 minor planets is <<1 — coverage, not reduction,
    is the limiting factor.
* **Orbit-first validation honesty:** an initial isolated injection (6/6
  detections, 0.298″ RMS) passed while using a double-subtraction of the
  observator's geocentric offset in `propagate_hypotheses` (1.3″ ephemeris
  bias). After correcting this physical error (unit test now verifies
  `propagate_hypotheses` against `predict_topocentric` to <0.03″), multi-seed
  in-field injection into real field-05 confusion gave 0/6 full recoveries at
  `max_iod=40` and 2/6 at 2000 IOD trials. The engine is therefore reported as
  **high-specificity, moderate-completeness**; the null result is robust for
  false positives but cannot exclude every unknown object in these cutouts.
* **ITF-only discovery search:** built a offline catalogue of **163,560
  same-night ITF tracklets** from 2018–2019 (154,708 with ≥3 observations;
  125,559 F51 Pan-STARRS; median linear RMS **0.108″**, median speed
  0.222°/day) and ran phase-space pair selection + two-body orbit
  determination + third-night corroboration (`scripts_nyenyezi003_itf_only_search.py`).
* **Honest status (audit close) and addendum:** no candidate moving object was
  initially justified; the ITF-only 20,000-seed search was intentionally left
  running and preserved. It **completed** at 2026-12-28 03:21:26 local after
  12,368.9 s: 2,521 IOD attempts → 325 pair orbits → **3 unmatched three-night
  links** (NY003-ITF-L01/L02/L03; RMS 0.112–0.319″, a = 2.12–2.29 au). 36
  JPL Horizons queries rejected all known-object shortlists; MPC CND returned
  only exact self-matches to the published ITF observations (an initial
  classification bug that treated these as known objects was corrected).
  The three links are strictly `candidate_moving_object` (level 2/5), with
  dossiers and trajectory plots in `results/NYENYEZI-004/dossiers/` and full
  details in `NYENYEZI-004_addendum_itf_only_completion.md`. They require
  authoritative MPC database cross-checking and precovery; **no discovery is
  claimed**. Next campaign also requires wider-sky linkage with a
  higher-completeness HelioLinC-style association stage.
