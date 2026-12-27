# NYENYEZI

Autonomous astronomical discovery research project — founded and led by **Isaac Kaimfa**.

NYENYEZI is an independent, reproducible research programme for identifying
previously unreported minor planets in public astronomical survey data. The
system combines classical image processing, statistical anomaly detection,
multi-epoch tracklet association, uncertainty-aware known-object elimination,
and machine learning — always with explicit separation between observations,
predictions and authoritative external confirmation.

**No candidate is labelled a discovery on the basis of a model score alone.**
Official discovery status can only be established by authoritative external
confirmation (IAU Minor Planet Center / JPL).

## Current campaign: NYENYEZI-002

**Active Archival Search for Previously Unreported Moving Solar-System Objects.**
Founder and research lead: **Isaac Kaimfa**.

NYENYEZI-002 builds on the validated ASTRA-001 baseline and searches authentic
public ZTF science and reference-subtracted difference images for moving
objects not explained by known minor planets, artefacts or satellites:

1. Metadata-driven selection of 15 ecliptic ZTF fields (`scripts_nyenyezi002_select_fields.py`).
2. Individual (never co-added) `sciimg.fits`, `mskimg.fits` and
   `scimrefdiffimg.fits.fz` cutouts with full SHA-256 provenance.
3. Precision association (`astra/tracking/association_v2.py`) with
   motion-significance gates, time-dependent search radii, acceleration-aware
   quadratic fits, photometric/morphological QC and global conflict resolution —
   **16× purity improvement** over ASTRA-001 at unchanged known-object recall.
4. Multi-stage known-object elimination: 1,517,131 JPL SBDB H≤20 asteroids,
   authoritative JPL Horizons ephemerides, and MPC Check Near-Duplicates.
5. Hard scientific quality gates before transparent candidate ranking,
   cross-survey precovery, preliminary orbit determination and draft ADES
   reporting (no automatic submission; MPC archival verification required).

Ranked fields: `results/NYENYEZI-002/search_field_catalogue.json`.  
Methods and findings: `papers/NYENYEZI-002_manuscript.md`.

## Completed baseline experiment: ASTRA-001

**Recovery of Known Asteroids from Public ZTF Observations.**

The first experiment establishes an end-to-end, scientifically valid baseline
on authentic public Zwicky Transient Facility (ZTF) science-image cutouts from
IRSA:

1. Query IRSA ZTF image metadata for a fixed ICRS position and time range.
2. Download public `sciimg.fits` and `mskimg.fits` cutouts with full provenance
   (source URL, acquisition time, SHA-256 digest).
3. Apply ZTF bad-pixel masks (ZSDS §10.3), saturation and cosmic-ray checks,
   and SEP background estimation.
4. Extract sources with SEP; compute calibrated astrometry (WCS), magnitudes
   (`MAGZP`) and per-detection centroid uncertainties.
5. Associate multi-epoch detections into linear tracklets using constrained
   RANSAC consensus and weighted least squares.
6. Propagate JPL SBDB osculating elements as a coarse two-body prefilter,
   then confirm every candidate with authoritative JPL Horizons ephemerides at
   exact mid-exposure times (observatory 675).
7. Quantify completeness, false positives, tracklet purity and astrometric
   residuals with bootstrap confidence intervals.

**Measured ASTRA-001 outcome:** 29 public ZTF exposures, 83,018 detections,
**3 known main-belt asteroids recovered** (100% of Horizons-predicted,
detectable in-field objects; small sample 3/3), mean astrometric residual
**0.517″** against JPL Horizons (95% CI 0.296–0.766″). Naive 3-point linear
tracklet association yielded 3,730 candidates with only 1 known-object match
(0.027% purity) — an honest, quantified limitation motivating follow-up work.

See [`docs/validation_report.md`](docs/validation_report.md) for measured
results and [`docs/research_log.md`](docs/research_log.md) for the decision
record, including failed approaches.

## Repository layout

```
astra/
  core/            configuration, data models, provenance manifest
  ingestion/       IRSA/ZTF metadata query and cutout downloader
  preprocessing/   FITS loading, ZTF masks, background estimation
  detection/       SEP source extraction and astrometric uncertainties
  tracking/        gnomonic astrometry, RANSAC tracklet association
  classification/  Random Forest baseline (leakage-safe group splits)
  orbit/           Keplerian propagation and topocentric ephemerides
  validation/      JPL SBDB/Horizons cross-matching and metrics
  reporting/       report assembly
astra/             shared core library (namespace retained for ASTRA-001 compatibility)
configs/           reproducible YAML experiment configurations
notebooks/         Google Colab notebook for ASTRA-001
data/              raw FITS (gitignored), processed catalogues, manifests
results/           experiment reports
papers/            manuscript drafts
docs/              architecture, research log, validation report, roadmap
tests/             unit tests for mathematical and numerical procedures
```

## Installation

Python 3.10+ on Google Colab or locally:

```bash
pip install -r requirements.txt
pytest -q
```

## Reproducing ASTRA-001

```bash
python scripts_fetch_astra001.py --config configs/astra001.yaml
python scripts_run_pipeline.py --config configs/astra001.yaml
python scripts_validate_field.py --config configs/astra001.yaml
```

Or run [`notebooks/ASTRA-001.ipynb`](notebooks/ASTRA-001.ipynb) in Google Colab
(no GPU required).

## Data provenance and licences

- ZTF public science images and metadata: Caltech/IPAC-IRSA
  ([IRSA ZTF API](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html)).
- Orbital elements and ephemerides: NASA/JPL Small-Body Database and Horizons
  via `astroquery`.
- Astrometric and photometric reductions: Astropy, SEP, SciPy, scikit-learn.

Large FITS files and credentials are excluded from version control. Every
downloaded file is registered in `data/raw/<experiment>/manifest.json`.

## Reproducing NYENYEZI-002

```bash
python scripts_nyenyezi002_select_fields.py --max-select 15
python scripts_nyenyezi002_search_fields.py --fields 1-15 --max-exposures 15
python scripts_nyenyezi002_ablate_association.py
python scripts_nyenyezi002_analyze_fields.py --fields 1-15
python scripts_nyenyezi002_make_gallery.py
```

## Status

ASTRA-001 is complete (validated known-object recovery baseline).
NYENYEZI-002 is the active discovery campaign. See `docs/research_log.md` for
the persistent decision record, including negative results.
