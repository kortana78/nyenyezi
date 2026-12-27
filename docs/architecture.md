# NYENYEZI — System Architecture

## Design principles

1. **Provenance first.** Every FITS product carries its IRSA URL, UTC download
   timestamp and SHA-256 digest in a JSON manifest. Derived catalogues record
   the configuration hash and source `obsid`s.
2. **Explicit uncertainty.** Every detection has a centroid uncertainty derived
   from FWHM/SNR plus a systematic astrometric floor; every tracklet carries
   weighted residuals and reduced chi-squared; every cross-match uses a
   documented positional error budget.
3. **Separation of observation and prediction.** Observed positions, two-body
   coarse prefilter predictions and JPL Horizons authoritative ephemerides are
   stored in distinct columns/files and never conflated.
4. **No automatic discovery claims.** Candidate status follows the eight-stage
   taxonomy in the project specification; only MPC/JPL confirmation can set
   `officially_designated`.

## Pipeline stages

| Stage | Module | Input | Output |
| --- | --- | --- | --- |
| Ingestion | `astra/ingestion/ztf.py` | IRSA IBE metadata API | `ObservationRecord` list, FITS cutouts, `manifest.json` |
| Preprocessing | `astra/preprocessing/fits_io.py` | `sciimg.fits`, `mskimg.fits` | `ProcessedImage` (background-subtracted, masked, WCS) |
| Detection | `astra/detection/sep_detector.py` | `ProcessedImage` | `Detection` records (x, y, RA, Dec, SNR, FWHM, mag, σ) |
| Tracking | `astra/tracking/astrometry.py`, `tracklet.py` | Multi-epoch detections | `TrackletCandidate` with weighted linear fit |
| Classification | `astra/classification/random_forest.py` | Tracklet features + labels | Reliability scores, leakage-safe metrics |
| Known-object elimination | `astra/validation/crossmatch.py`, `astra/orbit/kepler.py` | JPL SBDB elements + Horizons | Positional residuals, match decisions |
| Validation | `astra/validation/metrics.py` | Recovery + tracklet results | Completeness, purity, residual statistics |
| Reporting | `scripts_validate_field.py` | All above | `validation_metrics.json`, report |

## Astrometric conventions

* Cutouts are produced server-side by IRSA with `center=ra,dec&size=...arcsec`;
  the FITS header retains the **original full-quadrant WCS** (`CRPIX`, `CRVAL`,
  `CD` matrix), so cutout pixel coordinates map exactly onto ICRS.
* SEP 0-based `(x, y)` match `astropy.wcs.WCS.pixel_to_world_values` conventions.
* ZTF `OBSJD` refers to the **start** of the exposure (DR24 documentation §9);
  ephemerides are evaluated at `OBSJD + EXPTIME / (2 × 86400)`.
* Tangent-plane projections use the gnomonic (TAN) equations with east = +ξ,
  north = +η. Round-trip precision is tested to < 1 microarcsec.

## Known-object elimination strategy

SBDB osculating elements are supplied at a recent epoch (2026), whereas
ASTRA-001 observations are from 2018. Two-body propagation over 8 years
accumulates planetary perturbations; validation against JPL Horizons for
(1) Ceres, (2) Pallas and (4) Vesta gives 3–8 arcsec error near the SBDB epoch
but **0.5–1.2 degrees** at 2018 (and up to ~10 deg for objects with planetary
encounters). Therefore:

1. A deliberately generous **5-degree two-body prefilter** over all 183k SBDB
   asteroids with H < 16 avoids false rejection of perturbed objects.
2. **JPL Horizons** (full n-body, exact mid-exposure times, observatory 675)
   provides authoritative ephemerides for every prefilter candidate.
3. Association uses a chi-squared built from per-detection centroid error plus
   an ephemeris systematic floor, not an arbitrary hard cutoff alone.

## Candidate status taxonomy

`raw_detection` → `unassociated_detection` → `tracklet_candidate` →
`known_object_match` | `unmatched_candidate` → `independently_validated_candidate` →
`submitted_candidate` → `officially_designated`.

ASTRA-001 currently exercises stages 1–4 and quantifies stage 5.
