# NYENYEZI: An Experimental Framework for Moving-Object Detection in Public Astronomical Survey Data — Methods, Results, and Computational Limitations

**Isaac Kaimfa**  
NYENYEZI research programme, 2026-12-28  
Repository: https://github.com/kortana78/nyenyezi  
*Experimental methods and computational investigation. Not an asteroid discovery announcement.*

---

## Abstract

We report the design, implementation, and honest negative result of NYENYEZI, an experimental computational framework for identifying previously unreported minor planets in public survey archives. Across ASTRA-001 (validated known-object recovery), NYENYEZI-002 (15-field ecliptic archival search), and NYENYEZI-003 (complete MPC Isolated Tracklet File ingestion plus an admissible-region orbit-first engine), the system processed 131 individual ZTF exposures (108,853 science and 26,602 difference-image detections across 9 of 15 selected fields) with full SHA-256 provenance, recovered 3/3 known asteroids in the ASTRA-001 baseline at 0.517″ mean residual and 5 known asteroids (10 detections) at 0.407″ mean residual during NYENYEZI-002 quality control, and improved tracklet purity 16-fold at unchanged known-object pair recall (0.60) using photometric/morphological and conflict-resolution gates. We downloaded and parsed all 8,871,637 observations of the MPC Isolated Tracklet File (2,481,476 unique designations) and built a 163,560-tracklet same-night catalogue from 2018–2019. Despite these engineering results, **no previously unreported asteroid was confirmed**: both tracklet-first and orbit-first searches produced zero gate-passing multi-night candidates, and the randomised-detection null control also produced zero. Correcting an approximately 1.3″ observer-position bias in the orbit propagator reduced multi-seed synthetic in-field injection recovery to 0/6 at the fast setting, demonstrating that the current engine has high specificity but unproven completeness. The searched sky area was ≈0.56 deg² (≈0.0014% of the sky), where fewer than one unreported V < 21 main-belt asteroid is expected; this negative result constrains no claim about the underlying population. We document the measured CPU, memory, and algorithmic scaling limits — dominated by per-pair Astropy ephemeris evaluation and O(N²)–O(N³) exhaustive linking — and outline a HelioLinC-style, injection-calibrated path forward.

---

## 1. Introduction

Ground-based time-domain surveys such as the Zwicky Transient Facility (ZTF; Bellm et al. 2019; Masci et al. 2019) produce large archives of epochal science and reference-subtracted difference images. Discovering a new minor planet requires not merely detecting a transient point source but linking multiple detections across nights into a trajectory consistent with a bound heliocentric orbit, and eliminating all known objects with authoritative ephemerides.

NYENYEZI (*Nyenyezi* = stars in Chichewa) was founded and led by Isaac Kaimfa to test whether an independent, reproducible computational pipeline built on public ZTF, JPL, and MPC data can reach discovery-grade candidates. This paper reports the complete experimental record, including the unsuccessful discovery outcome, the measured computational bottlenecks, and the lessons from synthetic recovery testing. **No new asteroid is claimed.**

---

## 2. Related methods and scientific background

Moving-object discovery traditionally forms same-night *tracklets* (typically 3–4 detections consistent with linear or great-circle motion) and links tracklets across nights via preliminary orbit determination (e.g., Gauss's method or range-seeded least squares), followed by human vetting and reporting to the IAU Minor Planet Center (Bellm et al. 2019, §3.6). With only a very short arc, the topocentric range ρ and range-rate ρ̇ are unconstrained by angles alone; Milani et al. (2004) formalise the physical *admissible region* in (ρ, ρ̇) and its sampling by virtual asteroids. Virtanen, Muinonen & Bowell (2001) develop *statistical ranging*, a Bayesian Monte Carlo inference of the orbital-element probability density for poorly observed objects. HelioLinC (Holman et al. 2018) avoids exhaustive pairwise linkage by transforming tracklets under hypothesised heliocentric ranges to a common epoch and clustering in O(N log N); its descendant HelioLinc3D (Heinze et al. 2022, 2023) is designed for Rubin/LSST-scale data.

NYENYEZI-002 implements the tracklet-first paradigm with strengthened statistical and photometric gates. NYENYEZI-003 adds an experimental orbit-first stage inspired by admissible regions and statistical ranging, while using importance weighting over a discretised grid rather than full posterior Monte Carlo sampling.

---

## 3. Data sources

- **ZTF public images and metadata:** IRSA IBE `ztf/products/sci` metadata and 900″/1800″ server-side cutouts of `sciimg.fits`, `mskimg.fits`, and fpack-compressed `scimrefdiffimg.fits.fz`, retaining original quadrant WCS (Bellm et al. 2019; Masci et al. 2019; IRSA ZTF API documentation).
- **JPL Small-Body Database (SBDB):** 182,988 H < 16 and **1,517,131 H ≤ 20** osculating asteroid elements used for coarse two-body prefilters.
- **JPL Horizons:** authoritative topocentric ephemerides at exact mid-exposure times for observatory 675 (Palomar).
- **MPC Isolated Tracklet File (ITF):** `https://minorplanetcenter.net/iau/ITF/itf.txt.gz`, 129,087,949 bytes, 8,927,548 lines; optical 80-column observation format (MPC `OpticalObs.html`, `ReadMe.txt`).
- **MPC Check Near-Duplicates (CND):** obs80-formatted duplicate/near-duplicate check with ≤60 s and ≤5″ criteria.
- **Pan-STARRS1 DR2 / Gaia DR3:** independent-survey coverage and stellar crowding metadata for field ranking (Chambers et al. 2016).

No credentials or proprietary data were used. Every downloaded file is registered with source URL, acquisition UTC, and SHA-256 in local manifests.

---

## 4. Pipeline architecture

1. **Field selection** (`astra/selection/field_selection.py`): 54-point ecliptic grid, IRSA metadata over JD 2458200–2458800, weighted score (cadence 0.30, quality 0.25, depth 0.15, Gaia crowding 0.15, Pan-STARRS coverage 0.15), ≥5° separation → 15 ranked fields.
2. **Ingestion** (`astra/ingestion/ztf.py`, `ztf_field.py`, `mpc_itf.py`): sequential throttled cutout downloads with resumable `.part` files and retries; ITF Range-chunk downloader (2 MiB chunks, 12 workers, per-chunk verification, provenance JSON).
3. **Preprocessing and detection** (`astra/preprocessing/fits_io.py`, `astra/detection/sep_detector.py`): ZTF bad-pixel masks, background estimation, cosmic-ray checks, SEP extraction on science and difference images, WCS astrometry, `MAGZP` photometry, centroid σ with a 0.35″ systematic floor; science/difference coincidence filter (≤1.5″).
4. **Association** (`astra/tracking/association_v2.py`; `astra/orbit/admissible_region.py`, `orbit_first_engine.py`): tracklet-first V2 and orbit-first admissible-region linking.
5. **Orbit determination** (`astra/orbit/kepler.py`, `astra/tracking/cross_night.py`): two-body Keplerian propagation, light-time iteration, Palomar topocentric correction, 6-parameter Cartesian least squares.
6. **Elimination and reporting** (`astra/validation/elimination.py`, `crossmatch.py`, `mpc_cnd.py`, `precovery.py`, `cross_survey.py`, `astra/reporting/ades.py`): SBDB → Horizons → CND; ADES PSV draft writer with submission disabled.

---

## 5. Association and orbit determination methods

### 5.1 Tracklet-first V2

Seed-pair motion significance and velocity-hypothesis deduplication, time-dependent association radii capped by a 1-day propagation window, up to 3 neighbours per exposure, weighted linear/quadratic trajectory fits, static-motion Δχ² rejection, photometric/FWHM consistency, and global conflict resolution. Nominal gates: `min_speed_deg_per_day = 0.06`, `max_speed_deg_per_day = 1.5`, `pair_motion_sigma = 4.0`, `association_sigma = 3.0`, `max_residual_rms_arcsec = 1.8`, `max_reduced_chi2 = 3.0`.

### 5.2 Orbit-first admissible region and statistical ranging

For a same-night pair, the transverse angular rate ω is inferred from the two directions; for each (ρ, ρ̇) grid node (13 log-spaced ρ values from 0.08–5 au × 11 ρ̇ offsets from −0.03 to +0.03 au/day), ω is Newton-corrected so the propagated *apparent* direction reproduces the second detection with emission-time light-time (epoch t₁ − ρ/c) and observer motion. Physical bounds retain bound heliocentric states with 0.3 ≤ a ≤ 60 au, e ≤ 0.9, q ≥ 0.25 au, r ∈ [0.5, 40] au. Epoch gates are set from the 90th-percentile angular spread of admissible-region predictions (capped at 600″), and multi-night trajectory consistency is scored by the minimum normalised χ² over all hypotheses before 6-parameter least-squares refinement and tight (≤3–12″) re-association. Posterior range and range-rate uncertainties come from importance weights exp(−cost/2) over consistent hypotheses. A Poisson chance-alignment probability scales the per-epoch detection density by the number of hypotheses and seed pairs.

---

## 6. Experimental methodology

- **Controlled ablation:** ASTRA-001 detections (83,018; 29 exposures; 7 Horizons-confirmed detections forming 5 same-object pairs) run through baseline and V2 variants (`association_ablation.json`).
- **Continuous QC:** JPL Horizons recovery of known asteroids in the active search fields, including faint V ≈ 21 objects (`known_object_elimination_report.md`).
- **Null control:** per-exposure RA/Dec randomised uniformly within the cutout, preserving exact cadence, detection density, and magnitude/SNR distributions; the full association stack is re-run on fields 05 and 09 (seed 42).
- **Synthetic injection:** a Keplerian main-belt object injected into real exposure times with 0.35″ Gaussian noise, tested both in isolation and embedded in real field-05 detections across six RNG seeds (20261227 + s).
- **Reproducibility:** configurations in `configs/`, campaign seed 20260411, all raw files SHA-256 registered, 34 passing unit tests (`pytest -q`).

---

## 7. Results

| Experiment | Verified measurement |
| --- | --- |
| ASTRA-001 known-object recovery | 29 exposures, 83,018 detections, 3/3 known asteroids, mean residual 0.517″ (95% CI 0.296–0.766″), RMS 0.611″ |
| ASTRA-001 naive association | 3,730 tracklets, 1 known match, purity 0.000268 |
| V2 ablation (ASTRA-001 data) | 232 tracklets, 1 known match, purity 0.004310 (16×), pair recall 0.60; `min_detections=4` → 0 tracklets / 0 recall |
| NYENYEZI-002 campaign | 8 fields, 120 exposures, 97,929 sci + 19,048 diff detections, 95 V2 tracklets, 0 multi-night links, 0 candidates |
| Continuous known-object QC | 72 Horizons-queried designations; 5 known objects recovered ≥2 epochs (10 detections), mean 0.407″, median 0.323″ |
| IOD machinery validation | real (487340): 4-point arc 0.193″ RMS; synthetic three-night orbit: 0.0002″ RMS |
| NYENYEZI-003 coverage | 131 exposures, 108,853 sci + 26,602 diff detections, 495 SHA-256-verified files, 0 mismatches; 8/15 fields complete, 1 partial, 6 not ingested (<200 MB cap) |
| MPC ITF | 129.1 MB, 8,927,548 lines, 8,871,637 parsed observations, 2,481,476 designations, 163,560-tracklet 2018–2019 catalogue (median RMS 0.108″) |
| ITF cross-reference | 135,913 ZTF detections vs ITF near-field: 0 CND matches; 187 ITF tracklets tested for cross-epoch links: 0 corroborated |
| Orbit-first field search | 1,018 seeds, 324,840 admissible propagations → 0 candidates; randomised null (2 fields) → 0 candidates |
| Injection recovery (corrected engine) | 0/6 full recoveries at `max_iod=40` in field-05 confusion |
| ITF-only cross-night search (completed) | 2,521 pair attempts → 325 pair orbits and **3 unmatched three-night links** (RMS 0.112–0.319″, a = 2.12–2.29 au); 36 Horizons queries rejected all known-object shortlists; CND hits were ITF self-matches only |

**Discovery status: zero confirmed new asteroids, zero candidate minor planets, zero independently corroborated candidates.** The three unmatched three-night ITF-only links are `candidate_moving_object` (level 2/5), pending authoritative MPC database cross-checking and precovery (`results/NYENYEZI-004/NYENYEZI-004_addendum_itf_only_completion.md`).

---

## 8. Computational limitations

On an Intel Core i5-8250U (8 logical CPUs, 8 GB RAM, ~6 GB free disk):

- **Association combinatorics:** unfiltered pair generation is O(N²) in per-exposure detections; 3-point linear association over 83,018 detections yielded 3,730 chance alignments (0.027% purity). V2 caps seed proliferation per velocity bin.
- **Admissible-region propagation:** 42–47 hypotheses per seed propagated to E epochs (O(H·E)); 324,840 propagations across 9 fields required ~241 s CPU (12.8–58.2 s per field).
- **Orbit-fit / ephemeris bottleneck:** 6-parameter `least_squares` calls invoke Astropy Earth/Sun barycentric and observatory GCRS calculations per residual evaluation with no cross-epoch cache reuse; cost scales approximately as O(n_seeds × nfev × E). The ITF-only search generated 2,521 phase-space pair candidates in 5.8 s, but all 2,521 pair IOD attempts required **12,368.9 s (3.44 h, ≈4.9 s/pair)** and yielded 325 pair orbits and 3 three-night links (`results/NYENYEZI-004/itf_only_computation_stdout.log`).
- **Catalogue and memory:** ITF streaming peaked near 550 MB RSS; 1,517,131 SBDB elements required 73.9 s for a single 5° field-cone propagation over 15 epochs.
- **Bandwidth and I/O:** IRSA cutout service degraded under concurrency (HTTP 503/IncompleteRead) and was serialised with 0.6 s throttling; the 129 MB ITF single stream at ~0.06 MB/s was reduced to ~4 min using 12 parallel Range requests. A user-imposed <200 MB cap stopped fields 10–15 ingestion.
- **Intractable versus under-resourced:** exhaustive O(N²)–O(N³) linking is fundamentally intractable at ITF scale (Holman et al. 2018). Our pending calculation is **under-resourced and unoptimised**, not fundamentally impossible: heliocentric common-epoch clustering (HelioLinC, O(N log N)), compiled ephemeris kernels, and checkpointing address the measured bottlenecks.

---

## 9. Negative results and lessons

An early isolated injection (6/6, 0.298″ RMS) was later traced to a **≈1.3″ double subtraction of the observatory offset** in `propagate_hypotheses`. After correcting the propagator and verifying <0.03″ agreement with `predict_topocentric`, multi-seed in-field injection gave **0/6** full recoveries at the fast setting (`validation_injection_multiseed.json`); a wider pre-correction ad-hoc run gave 2/6. The current engine therefore has **high specificity but unproven completeness**, and the null result cannot be interpreted as evidence of an empty sky.

Core lessons: linear 3-point association is dominated by chance star alignments; ≥3-night orbit consistency and authoritative ephemerides are indispensable; completeness and purity must be reported jointly; coverage and cadence (0.56 deg², 14–15 exposures/field, 2–3 per night) dominate algorithmic refinement; computational efficiency is itself a research problem.

---

## 10. Future work

Phase I establishes injection-calibrated completeness curves and astrometric uncertainty calibration; Phase II profiles and replaces the per-pair ephemeris bottleneck with HelioLinC-style clustering, compiled kernels, and checkpointing; Phase III completes fields 10–15 and expands to ATLAS/Pan-STARRS and wider ZTF catalogues; Phase IV applies discovery-grade independent confirmation and MPC procedures only where justified. Full details in `docs/NYENYEZI_FUTURE_ROADMAP.md`.

---

## 11. References

1. Bellm, E. C., Kulkarni, S. R., Graham, M. J., et al. (2019). "The Zwicky Transient Facility: System Overview, Performance, and First Results." *Publications of the Astronomical Society of the Pacific*, 131(995), 018002. DOI: 10.1088/1538-3873/aaecbe.
2. Masci, F. J., Laher, R. R., Rusholme, B., et al. (2019). "The Zwicky Transient Facility: Data Processing, Products, and Archive." *PASP*, 131(995), 018003. DOI: 10.1088/1538-3873/aae8ac.
3. Chambers, K. C., Magnier, E. A., Metcalfe, N., et al. (2016). "The Pan-STARRS1 Surveys." arXiv:1612.05560. DOI: 10.48550/arXiv.1612.05560.
4. Tonry, J. L., Denneau, L., Heinze, A. N., et al. (2018). "ATLAS: A High-Cadence All-Sky Survey System." *PASP*, 130(993), 064505. DOI: 10.1088/1538-3873/aabadf.
5. Milani, A., Gronchi, G. F., De' Michieli Vitturi, M., & Knežević, Z. (2004). "Orbit determination with very short arcs. I admissible regions." *Celestial Mechanics and Dynamical Astronomy*, 90, 57–85. DOI: 10.1007/s10569-004-6593-5.
6. Virtanen, J. M., Muinonen, K., & Bowell, E. (2001). "Statistical ranging of asteroid orbits." *Icarus*, 154(2), 412–431. DOI: 10.1006/icar.2001.6592.
7. Holman, M. J., Payne, M. J., Blankley, P., Janssen, R., & Kuindersma, S. (2018). "HelioLinC: A Novel Approach to the Minor Planet Linking Problem." *The Astronomical Journal*, 156, 135. DOI: 10.3847/1538-3881/aad69a.
8. Heinze, A., Eggl, S., Jurić, M., et al. (2023). "HelioLinc3D: advances and challenges in multi-night asteroid linking." *Bulletin of the AAS*, 55(8), 405.03.
9. Caltech/IPAC-IRSA (2026). *ZTF Image Backend Service API documentation*. https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html
10. IAU Minor Planet Center (2026). *Format for Optical Astrometric Observations of Comets, Minor Planets and Natural Satellites*. https://www.minorplanetcenter.net/iau/info/OpticalObs.html
11. IAU Minor Planet Center (2015). *Isolated Tracklet File ReadMe*. https://minorplanetcenter.net/iau/ITF/ReadMe.txt ; ITF data: https://minorplanetcenter.net/iau/ITF/itf.txt.gz
12. NASA/JPL (2026). *Small-Body Database* and *Horizons* ephemeris system (accessed via Astroquery).
