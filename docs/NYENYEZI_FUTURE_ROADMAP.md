# NYENYEZI — Future Research Roadmap (Experimental Closure)

**Lead:** Isaac Kaimfa  |  **Date:** 2026-12-28  
**Status:** Planning document. No discovery is promised and no deadline is asserted.  
**Baseline:** `results/NYENYEZI-004/NYENYEZI-004_final_research_report.md`.

The highest-priority unresolved problem is **demonstrated completeness**: after correcting the ≈1.3″ ephemeris bias, the current orbit-first engine recovered **0/6** synthetic in-field injections at its fast setting (`validation_injection_multiseed.json`). Every expansion of sky coverage is scientifically worthless until recovery probability as a function of magnitude, cadence, and sky density is measured.

---

## Phase I — Reliability

1. **Improve injection recovery.**
   - Re-run the 6-seed (then ≥100-seed) injection benchmark with the corrected propagator, sweeping `max_iod`, gate widths, magnitude consistency, and admissible-region grid density.
   - Decompose rejection reasons using the instrumented counters already in `astra/orbit/orbit_first_engine.py` (`mag`, `velocity`, `4pt_orbit`, `tight_assoc`, `final_fit`, `physical`) and target the dominant loss stage.
   - Add real-asteroid injection tests derived from Horizons ephemerides at exact exposure times (complementing synthetic Keplerian injections).
2. **Establish completeness curves.**
   - Measure recovery fraction versus apparent magnitude (V ≈ 17–22), nightly cadence (2/3/4 exposures), arc length, and ecliptic latitude; publish receiver-operating-characteristic curves jointly with false-positive rates.
3. **Test astrometric uncertainty calibration.**
   - Compare SEP centroid σ plus the 0.35″ systematic floor against observed−Horizons residuals across SNR and seeing bins; calibrate a per-detection covariance model.
   - Validate topocentric observer positions for non-Palomar ITF observatories (F51, G96, F52, …) before cross-survey orbit fits.
4. **Benchmark false-positive rates.**
   - Expand the randomised-detection null control from 2 fields to all fields and to ITF tracklet permutations; report expected false links per unit sky area and per 10⁶ candidate pairs.

---

## Phase II — Computational efficiency

1. **Profile actual bottlenecks.**
   - Use `cProfile`/`line_profiler` on the pending ITF-only workload (`scripts_nyenyezi003_itf_only_search.py`) and on `solve_cross_night_orbit`; quantify Astropy ephemeris calls per second versus pure-Python arithmetic.
2. **Optimize candidate filtering.**
   - Implement heliocentric common-epoch transformation and KD-tree clustering (HelioLinC-style, O(N log N) in tracklet count; Holman et al. 2018) to replace per-pair orbit fitting on 2,521 and eventually 163,560+ tracklets.
   - Replace per-epoch Astropy `get_body_barycentric` calls with vectorised ephemeris interpolation or precomputed Earth barycentric tables over the campaign window.
3. **Introduce checkpointing and resumable execution.**
   - Persist phase-space candidates, pair-orbit solutions, and partial third-night results to disk after every chunk so interrupted runs resume without repeating 1+ hours of CPU work.
4. **Evaluate parallelization and compiled numerical routines.**
   - Benchmark multiprocessing over independent sky/epoch partitions on the 8-logical-CPU host; port Kepler propagation and χ² association to NumPy-vectorised or Cython/Numba/C++ kernels.
5. **Compare CPU and GPU suitability based on measured workloads.**
   - Profile before choosing: the current bottleneck is scalar Astropy ephemeris evaluation and Python loop overhead, not dense linear algebra, so CPU vectorisation/compilation is likely to dominate; GPU evaluation is justified only if large-batch orbit propagation becomes the measured hotspot.

---

## Phase III — Expanded observations

1. **Complete remaining ZTF fields.**
   - Resume ingestion of fields 10–15 when bandwidth permits, preserving sequential throttled downloads and SHA-256 manifests; re-run the validated association stack on all 15 fields.
2. **Expand coverage systematically.**
   - Move from narrow 0.56 deg² cutouts toward full ZTF quadrant catalogues or public alert/detection releases; record exact sky-area and cadence coverage per experiment.
3. **Investigate ATLAS and Pan-STARRS.**
   - Use ATLAS (Tonry et al. 2018) and Pan-STARRS1 DR2 (Chambers et al. 2016) for independent-epoch detections and precovery; build observatory-specific topocentric corrections and astrometric error models.
4. **Resolve the three existing ITF-only candidate moving objects first.**
   - Query the current MPC database / MPChecker for `NY003-ITF-L01/L02/L03` (`results/NYENYEZI-004/dossiers/`) to determine whether their ITF tracklets have since been linked to official designations; only then attempt precovery or follow-up.
5. **Explore cross-survey precovery and follow-up.**
   - Propagate preliminary orbits backward and forward with uncertainty envelopes (`astra/validation/precovery.py`, `cross_survey.py`) to seek archival confirmations before any MPC submission.

---

## Phase IV — Discovery-grade validation

1. **Independent candidate confirmation.**
   - Require multi-night, multi-survey detections with sub-arcsecond orbit residuals, calibrated astrometric uncertainties, and Poisson chance probability below a pre-registered threshold.
2. **Archival searches.**
   - Check candidate positions against ZTF, Pan-STARRS, ATLAS, and the full MPC archive (CND) at epoch-appropriate ephemerides.
3. **Accurate orbital solutions.**
   - Extend two-body preliminary orbits to planetary-perturbed fits where the arc warrants; report covariance or posterior element intervals rather than single deterministic elements.
4. **MPC submission procedures, where justified.**
   - Only after independent corroboration and authoritative known-object elimination, prepare ADES PSV rows for human review and MPC staff verification (`astra/reporting/ades.py`; automatic submission remains disabled).

---

## Guiding principle

NYENYEZI will not manufacture a candidate to claim a discovery. Progress is measured by validated completeness, quantified false-positive control, reproducible provenance, and honest negative results.
