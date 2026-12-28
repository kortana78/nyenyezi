# NYENYEZI-004 — Final Research Report: Experimental Closure, Computational Limits, and Negative Result

**Project:** NYENYEZI (*Nyenyezi* = stars, Chichewa) — An Experimental Computational Framework for Asteroid Detection Using Public Astronomical Survey Data  
**Founder and research lead:** Isaac Kaimfa  
**Date:** 2026-12-28  
**Repository:** https://github.com/kortana78/nyenyezi (branch `main`)  
**Code version audited:** working tree on commit `d9978ae23680f9b758b2ac43f9207e684e6f0e4d` plus uncommitted NYENYEZI-003 artefacts documented below; `pytest -q` → **34 passed**.  
**Addendum (2026-12-28):** the ITF-only computation subsequently **completed**, yielding 3 unmatched three-night candidate moving objects. See `results/NYENYEZI-004/NYENYEZI-004_addendum_itf_only_completion.md`; Sections C, D.3 and I below reflect the completed result.

---

## A. Research objective

The original objective was to investigate whether public astronomical survey data (ZTF science and difference images, JPL SBDB/Horizons ephemerides, and the MPC Isolated Tracklet File) together with image processing, statistical association, and orbital mechanics can support the identification of **previously unreported moving solar-system objects**, with the long-term aim of an independently verified minor-planet discovery and appropriate discovery credit.

The guiding rule throughout: **no candidate is promoted to a discovery on a model score or an unmatched detection alone**; official status can only come from authoritative MPC/JPL confirmation.

---

## B. Work actually completed

### B.1 ASTRA-001 — validated known-object recovery baseline (commit `4008bd6`)

- Public Caltech/IPAC-IRSA ZTF IBE metadata query and server-side cutout download (`sciimg.fits`, `mskimg.fits`) with SHA-256 provenance manifests; 1800″ cutouts at the targeted field centred on RA 253.834°, Dec +8.683°.
- ZTF bad-pixel mask application, background estimation, SEP source extraction, WCS astrometry, `MAGZP` photometry, and per-detection centroid uncertainty.
- Gnomonically linearised weighted tracklet fitting with constrained RANSAC consensus; Keplerian two-body propagation with light-time and Palomar topocentric correction; 5° JPL SBDB prefilter followed by authoritative JPL Horizons ephemerides at mid-exposure.
- **Measured outcome:** 29 exposures, 83,018 detections, **3 known asteroids recovered** — (285862), (45258), (52035) — 100% (3/3) of Horizons-predicted detectable in-field objects; mean observed−Horizons residual **0.517″** (95% CI 0.296–0.766″), RMS 0.611″, max 1.045″. Naive 3-point linear association produced 3,730 tracklets with only 1 known-object match (**purity 0.000268 = 0.027%**).
- Diagnostic corrections recorded in `docs/research_log.md`: astrometric floor raised from 0.10″ to 0.35″ (faint-centre scatter at SNR ≈ 10); KD-tree consensus index mismatch fixed.

### B.2 NYENYEZI-002 — active archival search and null result (commits `398a6ce`–`d9978ae`)

- Metadata-driven selection of **15 ecliptic ZTF fields** (≥5° mutual separation) from a 54-point grid over MJD 2458200–2458800, scored on cadence, quality, depth, Gaia DR3 crowding, and Pan-STARRS DR2 coverage (`results/NYENYEZI-002/search_field_catalogue.json`).
- Individual-exposure (never co-added) `sciimg.fits`, `mskimg.fits`, and fpack-compressed `scimrefdiffimg.fits.fz` 900″ cutouts with full SHA-256 provenance; sequential throttled downloads (0.6 s) after IRSA HTTP 503/IncompleteRead failures under concurrency.
- Association V2 (`astra/tracking/association_v2.py`) with motion significance, velocity deduplication, time-dependent radii, multi-neighbour consensus, linear/quadratic fits, static-motion Δχ², photometric/morphological QC, and global conflict resolution. Controlled ablation on identical ASTRA-001 data (83,018 detections, 29 exposures, 7 Horizons-confirmed detections, 5 same-object pairs; `results/NYENYEZI-002/association_ablation.json`):

| Variant | Tracklets | Known-object tracklets | Purity | Pair recall |
| --- | ---: | ---: | ---: | ---: |
| ASTRA-001 baseline (3-point linear) | 3,730 | 1 | 0.000268 | 0.60 |
| V2 full | 232 | 1 | 0.004310 (**16×**) | 0.60 |
| − photometric QC | 946 | 1 | 0.001057 | 0.60 |
| − conflict resolution | 275 | 1 | 0.003636 | 0.60 |
| V2 with `min_detections=4` | 0 | 0 | — | 0.00 |

- Multi-stage known-object elimination: **1,517,131** JPL SBDB H ≤ 20 asteroid elements (5° cone), exact-epoch JPL Horizons ephemerides (observatory 675), and MPC Check Near-Duplicates (CND) in obs80 format.
- Continuous QC recovery of **5 known objects** across 7 fields with ≥2 epochs (10 matched detections), mean observed−Horizons separation **0.407″**, median **0.323″** (`known_object_elimination_report.md`), including faint objects (487340) and (2013 SM119) at V ≈ 21.3–21.4. Preliminary orbit determination validated on real (487340) at **0.193″ RMS** (4-point arc) and on a synthetic three-night orbit at **0.0002″ RMS**.
- Campaign result: 8 fields / 120 exposures / 97,929 science + 19,048 difference detections; 95 V2 tracklets (all chance alignments); 6,000 physically screened nightly-pair combinations in field 05 → **0 corroborated orbit links**, **0 gate-passing candidates** (`campaign_report.md`, `candidate_catalogue.json`).

### B.3 NYENYEZI-003 — escalation, MPC ITF, and orbit-first engine (working tree, 2026-12-27/28)

- **Complete coverage under a <200 MB user bandwidth cap:** field-09 `.part` downloads resumed (7 partial files; 4 products completed before the cap); all 14 complete on-disk field-09 exposures reduced offline (11,800 science + 2,897 difference detections). Final `results/NYENYEZI-002/search_coverage_complete.json`: **8 fields complete, 1 partial, 6 not ingested** (`not_ingested_bandwidth_cap`); **131 exposures, 108,853 science + 26,602 difference detections; 495 SHA-256-verified raw files, 0 mismatches**. High-cadence clusters investigated offline from cached metadata for fields 05 (4 nights with 3-exposure triplets), 09 (6), and 13 (6) (`high_cadence_clusters.json`).
- **MPC Isolated Tracklet File** (`astra/ingestion/mpc_itf.py`, `astra/ingestion/itf_index.py`): resumable 2 MiB Range-chunk downloader with 12 parallel workers and provenance JSON — **129,087,949 bytes, 8,927,548 lines, SHA-256 `009626868abba21d737f24099a33980c23ea987d74941680aeaf9bfd2923dfa4`**; parsed **8,871,637 obs80 observations, 2,481,476 unique designations**, 7,195 I41 (ZTF/Palomar) observations, and 3,373 observations / 972 same-night tracklets within 1° of our fields in 2018–2019.
- **ITF cross-reference:** 0 CND-style matches (≤60 s, ≤5″) between our 135,913 ZTF detections and near-field ITF observations; **187 real ITF isolated tracklets** tested for cross-epoch links to ZTF by the orbit-first engine → **0 corroborated links** (`itf_crossmatch.json`, `itf_cross_epoch_links.json`).
- **Orbit-first discovery engine** (`astra/orbit/admissible_region.py`, `astra/orbit/orbit_first_engine.py`, `scripts_nyenyezi003_orbit_first.py`): admissible region in topocentric `(ρ, ρ̇)` with Newton-corrected transverse angular rate under emission-time light-time and observer motion, physical solar-system bounds, epoch gates derived from the admissible-region prediction spread, statistical-ranging phase-space ranking, Viterbi/beam multi-night consistency, 6-parameter Cartesian least-squares orbits, importance-weighted Bayesian posterior over admissible hypotheses, Poisson chance-alignment probability, and a randomised-detection null control (preserving cadence and per-exposure density).
- **Full field search:** 1,018 seeds, 324,840 admissible propagations over fields 01–09 → **0 gate-passing candidates**; randomised null (fields 05, 09) → **0 candidates** (`orbit_first_comparison.md`).
- **ITF-only tracklet catalogue and search:** offline catalogue of **163,560 same-night ITF tracklets** (154,708 with ≥3 observations; 125,559 F51 Pan-STARRS; median linear RMS **0.108″**, median speed **0.222°/day**). Phase-space prefilter on 20,000 primary seeds produced **2,521 pair candidates**; cross-night orbit linking is **still running** (Section D.7; preserved, not terminated).
- **Automated testing:** 34 unit tests pass (`pytest -q`), including 4 new admissible-region/ITF-parser/ephemeris-consistency tests in `tests/test_admissible_region.py`.

---

## C. Results — strict classification

| Category | Measured result | Evidence |
| --- | --- | --- |
| **1. Engineering achievements** | Reproducible ZTF ingestion, FITS/mask/SEP reduction, WCS astrometry, V2 association, SBDB/Horizons/CND elimination, resumable ITF downloader/parser, admissible-region orbit-first engine, provenance manifests, 34 passing tests | `astra/`, `scripts_*`, `tests/`, manifests |
| **2. Computational experiments** | V2 ablation 16× purity at unchanged recall; orbit-first 1,018 seeds / 324,840 propagations; randomised null 0 candidates; ITF cross-reference 0 matches; 163,560-tracklet ITF catalogue built | `association_ablation.json`, `orbit_first_comparison.md`, `itf_index_summary.json` |
| **3. Recovery of already-known asteroids** | ASTRA-001: 3/3 known (mean 0.517″); NYENYEZI-002 QC: 5 known objects / 10 detections (mean 0.407″, median 0.323″); faint V ≈ 21.3–21.4 recoveries | `validation_metrics.json`, `known_object_elimination_report.md` |
| **4. Unconfirmed candidate associations** | **0** multi-night unmatched orbit links in ZTF fields; **0** cross-epoch ITF↔ZTF links. The completed ITF-only search produced **3 unmatched three-night candidate moving objects** (RMS 0.112–0.319″, a = 2.12–2.29 au) that survived SBDB/Horizons elimination; CND hits are ITF self-matches only — **not candidate minor planets** | `candidate_catalogue.json`, `itf_cross_epoch_links.json`, `itf_only_eliminated.json`, `NYENYEZI-004_addendum_itf_only_completion.md` |
| **5. Confirmed new discoveries** | **0. No new asteroid was confirmed.** No discovery is claimed, no ADES observations were prepared for submission, and no candidate dossiers or FITS cutouts were justified | all campaign reports |

**Explicit statement:** NYENYEZI has **not** confirmed a new minor planet. Single-exposure difference detections and chance multi-epoch alignments are classified only as *unmatched detections*, never as discoveries.

---

## D. Computational limitations

**Measured hardware:** Intel Core i5-8250U @ 1.60 GHz (4 cores / 8 logical CPUs), **8 GB RAM**, ≈6 GB free disk at audit time. All timings below are measured from actual artefacts or session logs, not extrapolated benchmarks.

### D.1 Detection density and association combinatorics

A single 900″ × 900″ ZTF cutout contains ~1,000–1,300 science detections per exposure (~600–13,000 in some fields) and ~100–200 difference detections. Forming all same-night detection pairs is O(N²) in detections per exposure; unconstrained 3-point association over 83,018 detections produced 3,730 mostly spurious tracklets (0.027% purity). V2 controls this with velocity-bin seed caps (`vel_bin_arcsec_per_day = 60`, `max_seeds_per_vel_bin = 3`, `max_promising = 4000`, `association_sigma = 3.0`), reducing 83,018 detections to 232 tracklets with 16× higher purity — but at 0.60 known-object pair recall. Raising `min_detections` to 4 eliminated all tracklets including the genuine 3-point known-object arc. **Completeness and purity are coupled through the association gate, not independent knobs.**

### D.2 Admissible-region propagation cost

Each seed pair generates **42–47** physical admissible hypotheses (ρ log-grid × ρ̇ offsets, Newton-corrected for light time). Propagating H hypotheses to E epochs costs O(H·E) Kepler solutions per seed. Measured field runtimes with the orbit-first engine (`results/NYENYEZI-003/field_*_orbit_first.json`): 12.8 s (field 01, 54 seeds, 18,180 propagations) to **58.2 s** (field 06, 200 seeds, 62,715 propagations); 9 fields total **324,840 propagations** in ~241 s CPU. The ITF-near-field linking run performed **346,606 propagations** in **102.8 s** across 187 real ITF tracklets. These costs are modest at the 9-field / 187-tracklet scale but grow linearly with seed count and epoch count.

### D.3 Orbit determination and Astropy ephemeris bottleneck (dominant)

`least_squares` refinement of a 6-parameter Cartesian state calls `predict_topocentric` at every residual evaluation; each call invokes `astropy.coordinates.get_body_barycentric` for Earth and Sun (with finite-difference velocity: effectively 5 body calls) plus `EarthLocation.get_gcrs`, and the cache key is per exact epoch tuple. Consequently, per candidate IOD attempt the Astropy ephemeris cost scales approximately as

> O(n_seeds × nfev × E_epochs)

with no cross-pair reuse when epoch sets differ. In `solve_cross_night_orbit` (up to 6 seeds × 120 nfev) this dominates wall time. This is the direct cause of the **3.44-hour runtime** of the NYENYEZI-003 ITF-only computation: 2,521 phase-space pair candidates were generated in **5.8 s**, but all 2,521 pair IOD attempts required **12,368.9 s (≈4.9 s per pair, ~297 MB RSS)** and produced 325 qualifying pair orbits and 3 three-night links. Its complete stdout is preserved in `results/NYENYEZI-004/itf_only_computation_stdout.log`. Third-night corroboration adds a second scaling wall: for each pair orbit with RMS ≤ 0.8″, `scripts_nyenyezi003_itf_only_search.py` evaluates topocentric ephemerides over up to ~tens of thousands of candidate tracklet epochs (O(N_tracklets) per passing pair) before a batch KD-tree lookup.

### D.4 Catalogue size and memory/I/O

- Full ITF streaming (8,927,548 lines) held one record at a time plus a 195,379-group dictionary and a 2.48M-designation set: peak RSS ≈ **550 MB**; parsing ~8.87M records took ≈103 s; catalogue generation (163,560 tracklets + compressed raw obs80 pickle) ≈10 min. On 8 GB RAM this is feasible; **full-sky or multi-year Python-dict groupings would exceed available RAM**.
- SBDB H ≤ 20 prefilter: **1,517,131** elements; a single 5° field-cone propagation over 15 epochs took **73.9 s** (field 05 `analysis.json`), versus 1.6 s for V2 association on the same field. Known-object elimination is I/O- and ephemeris-bound, not association-bound.
- IRSA cutout service returned HTTP 503 / `IncompleteRead` under >1 concurrent worker; downloads were serialised with 0.6 s throttle (2–3.2 MB cutout in 4–12 s). ITF single-stream throughput was ~0.06 MB/s (~36 min for 129 MB), reduced to **~4 min** using 12 parallel HTTP Range chunks. User bandwidth cap (<200 MB additional transfer) halted fields 10–15 ingestion.

### D.5 Cost of Bayesian/statistical orbit inference

Our Bayesian uncertainty treatment is **importance weighting over a fixed ~45-point admissible-region grid** (weights ∝ exp(−cost/2)), giving posterior mean ± σ for (ρ, ρ̇). It is **not** a full Monte Carlo / MCMC posterior over the six-dimensional orbital phase space. A rigorous statistical-ranging or MCMC posterior (Virtanen et al. 2001) with thousands of ephemeris evaluations per object would multiply the per-seed cost by 10²–10⁴, which is not affordable on this hardware at thousands of seeds.

### D.6 Trade-offs, and intractable vs merely under-resourced

Exhaustive tracklet-to-tracklet linking scales as O(N²) in pairwise comparisons and O(N³) in classical survey movers (MOPS; Holman et al. 2018). That exhaustive strategy is **fundamentally intractable** at ITF/survey scale. Our completed ITF-only search (3.44 h for 20,000 primary seeds / 2,521 pair candidates) is **under-resourced and unoptimised, not fundamentally intractable**: HelioLinC (Holman et al. 2018) transforms tracklets to heliocentric state hypotheses at a common epoch and clusters them in O(N log N), and compiled C++ implementations (HelioLinc3D) process millions of tracklets. The present Python/Astropy implementation lacks heliocentric common-epoch clustering, compiled ephemeris kernels, checkpointing, and parallel execution — all of which are required before the full 163,560-tracklet catalogue (not just 20,000 sampled primary seeds) can be searched routinely.

### D.7 Attribution of limitations

| Cause | Examples |
| --- | --- |
| **Available hardware** | i5-8250U / 8 GB RAM: ~65 min CPU without reaching 250 IOD pairs; 6 GB free disk constrains cached cutouts |
| **Data coverage** | 0.56 deg² (≈0.0014% of sky); 9 of 15 fields ingested; cadence 14–15 exposures over months, usually 2–3 per night |
| **Algorithmic design** | Per-pair Astropy ephemeris calls; O(N_tracklets) third-night corroboration; no heliocentric common-epoch clustering; no checkpointing; conservative gate tuning (0/6 fast in-field injection) |

More compute alone would **not** guarantee discovery: without wider sky coverage and O(N log N) linking, even an ideal linker has few unreported objects to find in 0.56 deg².

---

## E. The injection-recovery problem

1. **Early isolated injection (pre-correction code):** a 6-detection / 3-night synthetic main-belt object injected into real field-05 exposure times with 0.35″ Gaussian noise was recovered 6/6 at **0.298″ RMS** (a = 2.10 au, e = 0.247). Critically, this run used `propagate_hypotheses` with a **double subtraction of the Palomar geocentric observer offset**, producing a systematic **≈1.3″ ephemeris bias** (later detected by a unit test comparing against `predict_topocentric`).
2. **Bias correction:** `propagate_hypotheses` now uses heliocentric Earth position once and subtracts the observatory offset once, with 3 light-time iterations; the unit test (`tests/test_admissible_region.py`) verifies agreement with `predict_topocentric` to **<0.03″**. `admissible_region` emission-time epochs and Newton signs were also corrected.
3. **Persisted multi-seed in-field result after correction:** `results/NYENYEZI-003/validation_injection_multiseed.json` records **0/6 full recoveries** for six 6-detection / 3-night injections into real field-05 confusion with `max_iod=40` (51.8 s total; 44–47 admissible hypotheses per seed). `validation_injection.json` likewise shows `recovered: false`.
4. **Ad-hoc high-budget run (pre-correction code):** in a session command with `max_iod=2000` (old beam-search engine, before the ≈1.3″ fix), **2/6** seeds recovered all 6 injected detections (seeds 1 and 3; 127.7 s total across 6 seeds; IOD attempts 1,164–1,956 per seed). This result has **no persisted JSON artefact** and was obtained with the biased propagator; it is reported for completeness, not as validation of the current code.

**Conclusion:** with the physically corrected ephemeris, the current orbit-first engine has **not demonstrated adequate completeness** — 0/6 at its fast setting, and only 2/6 under a much wider, pre-correction search budget. The engine is therefore characterised as **high-specificity, low-to-unknown completeness**. This prevents any claim that the null result excludes all unreported objects, and it is the single most important unresolved research problem (completeness calibration).

---

## F. Why no new asteroid was confirmed

- **Coverage:** 9 × 900″ cutouts ≈ 9 × (0.25°)² = **0.56 deg²**, about **0.0014% of the celestial sphere**. The expected number of previously unreported V < 21 main-belt asteroids transiting this area in 2018–2019 is well below one. A null result here is scientifically unsurprising and **does not establish that no undiscovered asteroids were present**.
- **Cadence and sensitivity:** 14–15 individual exposures per field spread over ~1–2 years, usually 2–3 exposures per night; real faint known asteroids at V ≈ 21.3–21.8 are detected at difference-image SNR ≈ 3.2–6.6, where centroid scatter approaches the 0.35″ systematic floor. Multi-night linking therefore requires near-optimal astrometry and association.
- **Association uncertainty:** admissible-regionrange/range-rate degeneracy from a 10-minute arc grows to hundreds of arcseconds after 1–3 days; gates wide enough to retain genuine orbits admit many random difference-image sources. Our strict sub-arcsecond, ≥3-night, ≥5-detection acceptance criteria suppress chance alignments but, as injection tests show, also reject genuine objects.
- **Known-object elimination:** demonstrably functional (5 known objects recovered at 0.407″ mean; 1,517,131 SBDB elements + Horizons + CND), so surviving candidates — had any existed — would have been distinguishable from known minor planets, subject to the caveat that our 2018–2019 ZTF frames are absent from the published MPC observation archive (0 CND matches).
- **Computational constraints:** the ITF-only search sampled 20,000 of 163,560 tracklets in 3.44 h and found 3 unmatched three-night candidate moving objects; full-catalogue cross-survey linking and injection-calibrated completeness curves require algorithmic and computational upgrades described in `docs/NYENYEZI_FUTURE_ROADMAP.md`.

---

## G. What we learned

1. **Three-point linear association manufactures chance alignments:** 3,730 tracklets with 0.027% purity from 83,018 detections; a 4-detection cut destroys genuine 3-point arcs (0 recall).
2. **Multi-night confirmation is essential:** genuine moving objects require ≥3 nights with a single physically plausible orbit; single-night arcs alone cannot establish candidacy.
3. **Known-object elimination must use authoritative ephemerides:** two-body elements propagated from 2026 to 2018 drift by 0.5–1.2°, so a 5° two-body prefilter plus exact-epoch JPL Horizons is mandatory.
4. **Synthetic recovery is non-negotiable:** the ≈1.3″ ephemeris bias was only discovered by unit-testing the propagator and re-running injections; an earlier apparently successful 6/6 recovery had masked a real physical error.
5. **Completeness and purity must be measured jointly:** 16× purity gain at unchanged 0.60 pair recall is meaningful only because both numbers were reported; the corrected 0/6 in-field recovery shows high specificity is insufficient on its own.
6. **Survey coverage and cadence dominate algorithmic sophistication:** 0.56 deg² and 2–3 exposures/night bound the achievable science before any optimizer is considered.
7. **Orbit-first methods are computationally demanding:** admissible-region propagation scales O(H·E) per seed; six-dimensional Bayesian inference and per-pair Astropy ephemeris calls are the dominant cost.
8. **Computational efficiency is itself a research problem:** O(N log N) heliocentric clustering (HelioLinC), compiled ephemerides, and checkpointing are prerequisites for discovery-grade linkage.

---

## H. Reproducibility and data management

- **Configurations:** `configs/astra001.yaml`, `configs/astra001_pilot.yaml`, `configs/nyenyezi002.yaml`.
- **Random seeds:** ASTRA-001/NYENYEZI-002 `seed: 20260411`; ITF-only tracklet sampling `20261227`; orbit-first field null control `42`; injection benchmark seeds `20261227 + s (s = 0…5)`; synthetic three-night orbit in `cross_night.py` uses a fixed RNG seed.
- **Provenance:** every raw FITS/ITF file is registered with URL, acquisition time, and SHA-256 in `data/raw/*/manifest.json` and `data/raw/mpc/itf.txt.gz.provenance.json`; 495 field files verified with 0 mismatches (`search_coverage_complete.json`).
- **Code-to-report mapping:** ASTRA-001 → commit `4008bd6`; NYENYEZI-002 → commits `398a6ce`–`d9978ae`; NYENYEZI-003 → this working tree (`astra/ingestion/mpc_itf.py`, `astra/ingestion/itf_index.py`, `astra/orbit/admissible_region.py`, `astra/orbit/orbit_first_engine.py`, `astra/orbit/itf_link.py`, `scripts_nyenyezi003_*.py`, `tests/test_admissible_region.py`).
- **Tests:** `pytest -q` → **34 passed** (recorded 2026-12-28).
- **Data management:** large raw FITS, the 129 MB ITF gzip, and derived large catalogues are excluded from Git via `.gitignore`; only provenance, compact summaries, scripts, configurations, and reports are committed. No credentials or tokens are included.

---

## I. ITF-only computation: preserved and completed (addendum)

The NYENYEZI-003 ITF-only search was intentionally left running at audit close and **completed** at 2026-12-28 03:21:26 local after **12,368.9 s** with **325 pair orbits and 3 three-night links** (RMS 0.112–0.319″). Authoritative SBDB/Horizons elimination (12 queries per link) accepted **0 known objects**; MPC CND returned only exact self-matches to the published ITF observations. The three links are classified strictly as `candidate_moving_object` (level 2/5), with dossiers and trajectory plots in `results/NYENYEZI-004/dossiers/`. Full details: `results/NYENYEZI-004/NYENYEZI-004_addendum_itf_only_completion.md`; complete stdout: `itf_only_computation_stdout.log`; status JSON: `audit_pending_computation.json`. **No discovery is claimed.**

---

## References

All cited reports and artefacts are in this repository. External references are listed in `papers/NYENYEZI_experimental_results_and_computational_limits.md`.
