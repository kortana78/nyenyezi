# ASTRA-001: Recovery of Known Asteroids from Public ZTF Observations

**Manuscript outline (internal draft — not submitted)**

Authors: Isaac Kaimfa (NYENYEZI)

## Abstract (draft)

We present ASTRA-001, the first end-to-end validation of the NYENYEZI
pipeline for autonomous moving-object discovery research using public Zwicky
Transient Facility (ZTF) science-image cutouts from the Caltech/IPAC Infrared
Science Archive. Across 29 public exposures of a Horizons-selected ecliptic
field, SEP source extraction yielded 83,018 astrometric detections. A two-stage
known-object elimination procedure — a 5° coarse two-body prefilter over
182,988 JPL Small-Body Database asteroids followed by authoritative JPL
Horizons n-body ephemerides — recovered all three catalogued main-belt
asteroids predicted to pass within the 0.25° cutout radius above the
per-epoch detection limit. Observed-minus-Horizons residuals have a mean of
0.517 arcsec (95% bootstrap CI 0.296–0.766 arcsec; RMS 0.611 arcsec).
Constrained-RANSAC linear tracklet association produced 3,730 candidates,
of which one matched a known asteroid (purity 0.027%), exposing chance star
collinearity as the dominant false-positive source in dense single-exposure
fields. We quantify these results and outline the required methodological
improvements for future candidate discovery.

## Sections

1. Introduction — public survey mining; ZTF; need for reproducible,
   uncertainty-aware, independent pipelines; discovery vs recovery.
2. Data and provenance — IRSA ZTF API, cutout WCS preservation, ZTF masks
   (ZSDS §10.3), exposure mid-times, SHA-256 manifest.
3. Methods
   3.1 Preprocessing and SEP source extraction; astrometric uncertainty model.
   3.2 Gnomonic tangent-plane astrometry and weighted linear tracklet fitting.
   3.3 Coarse two-body SBDB prefilter and JPL Horizons confirmation;
       why 8-year two-body propagation requires a 5° prefilter.
   3.4 Validation metrics and bootstrap uncertainty.
4. Results — recovery table, residual distribution, tracklet purity and
   minimum-detection ablation, numerical tests (23 passing unit tests).
5. Discussion — false-positive mechanism, astrometric floor calibration,
   small-sample completeness, limitations.
6. Future work — NYENYEZI-002 multi-field validation, difference imaging,
   acceleration-aware association, Random Forest / CNN comparison, preliminary
   orbit determination and Monte Carlo uncertainty propagation.
7. Data availability and attribution — ZTF/Caltech/IPAC, NASA/JPL SBDB &
   Horizons, IAU MPC; code and manifests in NYENYEZI repository.

## Key measured numbers (source: `data/processed/astra001/validation_metrics.json`)

| Quantity | Value |
| --- | --- |
| Exposures / detections | 29 / 83,018 |
| SBDB prefilter / Horizons confirmed | 88 / 88 |
| In-FOV detectable known objects / recovered | 3 / 3 |
| Mean residual (95% CI) | 0.517″ (0.296–0.766″) |
| RMS / 95th percentile residual | 0.611″ / 0.993″ |
| Tracklets / known-object matches | 3,730 / 1 (purity 0.027%) |
