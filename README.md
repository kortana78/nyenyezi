# NYENYEZI

*Nyenyezi* means **stars** in Chichewa. NYENYEZI is an independent, reproducible computational research programme founded and led by **Isaac Kaimfa**, investigating whether public astronomical survey data and orbital-mechanics software can support the identification of previously unreported moving solar-system objects.

> **Honest status (2026-12-28): NYENYEZI has NOT confirmed a new asteroid.**
> The project built and ran a real detection, association, orbit-determination, and known-object-elimination stack against authentic ZTF images and the full MPC Isolated Tracklet File. The discovery experiments produced an **honest null result**. No candidate was manufactured, no quality gate was relaxed, and no observations were submitted to the Minor Planet Center.

## What the project investigates

1. Can individual public ZTF science and reference-subtracted difference images yield astrometry good enough to recover faint known asteroids?
2. Can multi-night tracklet-first and orbit-first association link sparse detections into physically plausible orbits while suppressing chance star alignments?
3. Can authoritative JPL Horizons ephemerides and MPC tools eliminate known objects reliably?
4. What computational and data-coverage limits prevent an independent small-scale pipeline from reaching a confirmed discovery?

## What has been implemented

- **ZTF ingestion** (`astra/ingestion/ztf.py`, `ztf_field.py`): IRSA IBE metadata queries, individual (never co-added) `sciimg.fits`, `mskimg.fits`, `scimrefdiffimg.fits.fz` cutouts, resumable `.part` downloads, SHA-256 provenance manifests.
- **Image processing and astrometry** (`astra/preprocessing/fits_io.py`, `astra/detection/sep_detector.py`, `astra/tracking/astrometry.py`): ZTF masks, background estimation, SEP extraction, WCS astrometry, `MAGZP` photometry, centroid uncertainties with a 0.35″ systematic floor.
- **Association**: tracklet-first V2 (`astra/tracking/association_v2.py`, 16× purity gain at unchanged known-object pair recall) and an experimental orbit-first admissible-region / statistical-ranging engine (`astra/orbit/admissible_region.py`, `orbit_first_engine.py`).
- **Orbit determination** (`astra/orbit/kepler.py`, `astra/tracking/cross_night.py`): two-body Kepler propagation, light-time iteration, topocentric parallax, 6-parameter Cartesian least squares.
- **MPC ITF tools** (`astra/ingestion/mpc_itf.py`, `itf_index.py`, `astra/orbit/itf_link.py`): resumable Range-chunk downloader, obs80 parser, streaming index, 163,560-tracklet catalogue.
- **Known-object elimination and reporting** (`astra/validation/`, `astra/reporting/`): 1,517,131 SBDB H ≤ 20 elements, JPL Horizons, MPC Check Near-Duplicates, precovery/cross-survey helpers, ADES PSV draft writer (submission disabled).

## What has and has not been demonstrated

**Demonstrated**

- ASTRA-001 baseline: 29 exposures, 83,018 detections, **3/3 known asteroids recovered**, mean observed−Horizons residual **0.517″** (95% CI 0.296–0.766″).
- V2 ablation on identical data: **3,730 → 232 tracklets**, purity **0.000268 → 0.004310 (16×)** at unchanged 0.60 pair recall.
- Continuous QC during NYENYEZI-002: **5 known asteroids** recovered at ≥2 epochs (10 detections), mean separation **0.407″**, including V ≈ 21.3–21.4 objects.
- Resumable download and parsing of the **complete 129 MB MPC ITF** (8,871,637 observations, 2,481,476 designations).
- Full SHA-256 provenance verification: **495 raw field files, 0 mismatches**.

**Not demonstrated**

- **No previously unreported asteroid was confirmed**; no candidate minor planet or independently corroborated candidate passed the quality gates.
- The corrected orbit-first engine recovered **0/6** synthetic in-field injections at its fast setting (`results/NYENYEZI-003/validation_injection_multiseed.json`); it is high-specificity with **unproven completeness**.
- The ITF-only cross-night search **completed** (3.44 h, 2,521 pair attempts) and found **3 unmatched three-night candidate moving objects** with 0.112–0.319″ orbit residuals; 36 JPL Horizons queries rejected known-object shortlists and MPC CND returned only ITF self-matches. These require authoritative MPC database cross-checking and precovery; see `results/NYENYEZI-004/dossiers/` and `NYENYEZI-004_addendum_itf_only_completion.md`.

## Why computational limits matter

The experiments ran on an Intel Core i5-8250U (8 logical CPUs, 8 GB RAM). Exhaustive per-pair orbit fitting with Astropy ephemeris calls is the dominant bottleneck: the pending ITF-only search had consumed ~3,885 s CPU without reaching its 250-pair checkpoint. The searched ZTF footprint was only ≈0.56 deg² (≈0.0014% of the sky) across 9 of 15 selected fields (fields 10–15 were not ingested under a <200 MB bandwidth cap). More compute alone would not guarantee discovery without wider sky coverage, O(N log N) heliocentric linking, and injection-calibrated completeness.

## Reproducing and extending the work

```bash
pip install -r requirements.txt
pytest -q                                   # 34 tests pass
python scripts_run_pipeline.py --config configs/astra001.yaml
python scripts_validate_field.py --config configs/astra001.yaml
python scripts_nyenyezi002_select_fields.py --max-select 15
python scripts_nyenyezi002_search_fields.py --fields 1-5 --max-exposures 12
python scripts_nyenyezi002_ablate_association.py
python scripts_nyenyezi003_offline_coverage.py
python scripts_nyenyezi003_itf_crossref.py
python scripts_nyenyezi003_orbit_first.py --validate
python scripts_nyenyezi003_orbit_first.py --run --fields 1-9 --max-seeds 200
python scripts_nyenyezi003_comparison_report.py
python scripts_nyenyezi003_science_report.py
```

Configurations are in `configs/` (campaign seed `20260411`); random seeds for null and injection experiments are documented in the closure report. Reproducibility notebooks: `notebooks/ASTRA-001.ipynb`, `notebooks/NYENYEZI-002.ipynb`. Large raw survey datasets and the 129 MB ITF are excluded from Git via `.gitignore`; provenance manifests and compact summaries are retained.

## Reports and manuscript

| Document | Path |
| --- | --- |
| **Final closure report & computational limits** | `results/NYENYEZI-004/NYENYEZI-004_final_research_report.md` |
| **Scientific manuscript (methods, results, limits)** | `papers/NYENYEZI_experimental_results_and_computational_limits.md` |
| **Future research roadmap** | `docs/NYENYEZI_FUTURE_ROADMAP.md` |
| Persistent research log / decisions | `docs/research_log.md` |
| NYENYEZI-002 campaign report | `results/NYENYEZI-002/campaign_report.md` |
| NYENYEZI-003 science report & orbit-first comparison | `results/NYENYEZI-003/NYENYEZI-003_science_report.md`, `orbit_first_comparison.md` |
| ITF-only completion addendum & dossiers | `results/NYENYEZI-004/NYENYEZI-004_addendum_itf_only_completion.md`, `results/NYENYEZI-004/dossiers/` |
| Completed computation audit & log | `results/NYENYEZI-004/audit_pending_computation.json`, `itf_only_computation_stdout.log` |

## Licence

See [`LICENSE`](LICENSE). Public ZTF/IRSA, MPC, and JPL data retain their respective archive terms and attribution.
