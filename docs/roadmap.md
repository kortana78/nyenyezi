# NYENYEZI — Research Roadmap

## Completed milestones (ASTRA-001 infrastructure)

- [x] Public ZTF ingestion with retries, resume and SHA-256 provenance
- [x] ZTF mask-aware preprocessing and SEP background estimation
- [x] SEP source extraction with WCS astrometry, `MAGZP` photometry and uncertainty
- [x] Gnomonic tangent-plane astrometry and weighted linear tracklet fitting
- [x] Vectorised constrained-RANSAC tracklet association
- [x] Keplerian two-body prefilter + JPL Horizons authoritative cross-matching
- [x] 20 passing unit tests for mathematical/numerical procedures
- [x] Google Colab notebook (no GPU)
- [x] Reproducible YAML configurations and documented research log

## NYENYEZI-003 status (2026-12-27, <200 MB bandwidth cap)

- [x] Resumable range-parallel MPC ITF download (129 MB, SHA-256 provenance)
      and full obs80 parsing (8,871,637 observations, 2,481,476 designations).
- [x] Offline field-09 recovery and complete search-coverage report
      (8 complete fields + 1 partial; 495 SHA-256-verified files, 0 mismatches).
- [x] High-cadence cluster investigation for fields 05, 09, 13 from cached metadata.
- [x] ITF cross-reference with ZTF detections (0 CND matches; 187 ITF tracklets
      tested for cross-epoch links, 0 corroborated).
- [x] Orbit-first discovery engine (admissible region, statistical ranging,
      Bayesian posterior, uncertainty-aware multi-night consistency, Poisson
      chance probability, null control) with 4 unit tests and injection checks.
- [x] ITF-only same-night tracklet catalogue (163,560 tracklets, median RMS 0.108″)
      and cross-night orbit-first search.
- [ ] Fields 10–15 ingestion and wider-sky linkage (deferred by bandwidth cap).

## NYENYEZI-002 status (2026-12-27)

- [x] Phase 1: 15 ranked ZTF ecliptic fields from real IRSA metadata, Gaia DR3
      crowding and MAST Pan-STARRS coverage.
- [x] Phase 2: individual (non-co-added) science + difference-image reduction
      with SHA-256 provenance; fields 1–8 complete (120 exposures).
- [x] Phase 3: precision association V2, 16× purity gain at unchanged recall
      (`results/NYENYEZI-002/association_ablation.json`).
- [x] Phase 3/7: Cartesian range-seeded cross-night orbit determination
      (synthetic 3-night recovery: exact elements, 0.0002″ RMS).
- [x] Phases 4/5: SBDB H≤20 two-body prefilter + JPL Horizons + MPC CND
      elimination; hard quality gates before transparent ranking.
- [ ] Phases 6–9: cross-survey precovery, candidate dossiers, gallery, ADES
      draft and campaign manuscript (in progress).
- [x] Project renamed **NYENYEZI**; published to
      `https://github.com/kortana78/nyenyezi` (branch `main`).

## Historical research questions (ASTRA-001 → NYENYEZI-002)

1. **Recovery completeness on the targeted field.** Measure how many of the
   Horizons-predicted known objects are recovered, their per-epoch positional
   residuals and the false-positive tracklet rate.
2. **Astrometric error budget.** Compare observed-minus-predicted residuals
   against the SEP centroid model; quantify systematic floor from ZTF SCAMP
   astrometry and filter/cadence dependence.
3. **Tracklet association ablation.** Vary minimum speed, association radius,
   chi-squared threshold and minimum epochs; measure precision/recall against
   Horizons ground truth. Test whether acceleration-aware (quadratic) trajectory
   fits reduce false links over >1-day baselines.
4. **Cross-night linking.** Extend within-night tracklets across nights using
   orbital-parallax-aware motion models rather than pure linear extrapolation.

## Medium-term (NYENYEZI-002 / ASTRA-003)

5. **Preliminary orbit determination.** Implement Gauss initial orbit
   determination from 3+ tracklets, least-squares refinement and Monte Carlo
   uncertainty propagation; validate against known numbered asteroids. Never
   present preliminary solutions as definitive.
6. **Baseline Random Forest + ablations.** Train on labelled Horizons-confirmed
   positives and realistic negatives, with group splits by exposure/night.
   Quantify which features (speed, residual RMS, SNR, FWHM, persistence)
   actually contribute.
7. **CNN cutout classifier.** Compare image-based classification against the
   conventional baseline on identical fixed test sets; investigate faint-object
   detection with matched filtering or difference imaging.
8. **Multi-survey association.** Add Pan-STARRS1 / IRSA cross-survey candidate
   linking with epoch-appropriate ephemerides and unified error budget.
9. **Near-Earth asteroid extension.** Broaden angular-speed bounds and add
   topocentric parallax handling for fast-moving objects.

## Long-term vision

An independently verifiable discovery pipeline whose candidate submissions are
backed by complete provenance, astrometric uncertainty, orbital solutions and
independent follow-up — with the aim of an officially designated minor planet
discovery credited to the NYENYEZI programme.
