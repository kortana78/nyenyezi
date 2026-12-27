# ASTRA-001 — Scientific Validation Report

**Title:** Recovery of Known Asteroids from Public ZTF Observations  
**Research lead:** Isaac Kaimfa  
**Date:** 2026-12-27  
**Configurations:** `configs/astra001.yaml` (primary), `configs/astra001_pilot.yaml` (negative control)  
**Machine-generated report:** `results/ASTRA-001/validation_report.md`  
**Metrics JSON:** `data/processed/astra001/validation_metrics.json`

---

## 1. Objective and acceptance criteria

ASTRA-001 tests whether the pipeline can recover **catalogued** moving
asteroids from authentic public ZTF images, measure their astrometry, and
compare observations with authoritative ephemerides.

| Acceptance target | Result | Status |
| --- | --- | --- |
| ≥10 usable exposures | **29** public ZTF science exposures (`infobits = 0`) | Met |
| ≥3 known moving objects recovered | **3**: (45258), (52035), (285862) | Met |
| Multiple observations per recovered object | **2, 3, 2** matched detections | Met |
| Reproducible coordinate measurements | WCS-preserving cutouts; 0.52″ mean residual vs Horizons | Met |
| Documented comparison with known-object predictions | JPL Horizons at exact mid-exposure epochs (675) | Met |

**No discovery is claimed.** All three recovered objects are numbered minor
planets listed in the JPL Small-Body Database.

---

## 2. Data and provenance

* **Field centre (ICRS):** RA 253.834°, Dec 8.683° (near the ecliptic), selected
  *a priori* from JPL Horizons ephemerides of known numbered main-belt
  asteroids so that ≥3 objects were predicted to transit a 0.5° cutout.
* **Time window:** MJD 58198–58249 (2018 March 21 – May 11).
* **Products:** 29 `sciimg.fits` + 29 `mskimg.fits` server-side cutouts,
  1800 × 1800 arcsec, retrieved from Caltech/IPAC IRSA
  (`ibe/data/ztf/products/sci`). Total ≈ 495 MB.
* **Provenance:** every file is registered in
  `data/raw/astra001_target/manifest.json` with its source URL, UTC acquisition
  timestamp, byte count, SHA-256 digest and archive metadata row.
  One interrupted transfer (`IncompleteRead`) was resumed successfully using
  the `.part` file and manifest check.
* **Image quality:** median background RMS 5.55 ADU; seeing 2.10–5.25 arcsec;
  ZTF pixel bad-pixel and source-detection bits applied per ZSDS §10.3.

*Negative control (pilot field A):* `configs/astra001_pilot.yaml` covers the
documented IRSA example position (255.9302, 11.8654) with 900″ cutouts,
28 exposures and 11,580 SEP detections. JPL Horizons confirms **zero** known
objects crossed that 0.25°-radius cutout; documented honestly in
`docs/research_log.md`.

---

## 3. Methods

1. **Astrometry.** IRSA cutouts retain the original full-quadrant WCS
   (`CRVAL`, `CRPIX`, `CD`); SEP 0-based `(x, y)` map directly onto ICRS.
   ``OBSJD`` is exposure *start*, so ephemerides are evaluated at
   ``OBSJD + EXPTIME/(2×86400)``. Centroid uncertainty combines
   `FWHM/(2.355×SNR)×pixel_scale` with a 0.35″ systematic floor (motivated by
   ZTF SCAMP residuals up to 0.7″, ZSDS INFOBITS bit 19).
2. **Tracklet association.** Vectorised constrained-RANSAC over consecutive
   exposure pairs with physical angular-speed bounds (0.02–1.0 deg/day),
   up to 3 candidate neighbours per exposure, weighted linear least squares in
   a gnomonic tangent plane, residual RMS and reduced χ² QC.
3. **Known-object elimination (two-stage).**
   * Coarse two-body prefilter over all 182,988 JPL SBDB asteroids with H < 16,
     propagated with our validated Keplerian + topocentric model. Multi-year
     planetary perturbations produce ~0.5–1.2° errors at 2018 (up to ~10° for
     some objects), so a deliberately generous **5°** prefilter is used to
     avoid false rejection.
   * Authoritative **JPL Horizons** full n-body ephemerides for all 88
     prefilter candidates at all 29 mid-exposure times, observatory 675.
   * Detection association uses a 5″ radius justified by the measured ZTF
     faint-source centroid error budget (~0.5″ typical, 1.0″ 95th percentile)
     plus ephemeris uncertainty.

---

## 4. Measured results

### 4.1 Completeness and recovery

| Quantity | Value |
| --- | --- |
| Coarse two-body prefilter candidates (5° radius) | 88 |
| Horizons ephemerides successfully retrieved | 88 / 88 |
| Known objects passing within 0.25° (900″) cutout radius at ≥2 epochs and V ≤ per-epoch mag limit | **3** |
| Known objects recovered (≥2 matched epochs) | **3** |
| **In-FOV detectable completeness** | **3/3 = 1.000** (small-sample) |
| Recovery fraction over all 88 coarse prefilter objects | 3/88 = 0.034 (most never entered the cutout) |
| SEP detections extracted | 83,018 |

| Designation | Recovered epochs | Mean separation | Max separation | Horizons V range | Instrumental r range |
| --- | ---: | ---: | ---: | ---: | ---: |
| (45258) 1999 YG18 | 2 | 0.652″ | 1.045″ | 18.83–19.50 | 19.12–19.28 |
| (52035) 2002 PS43 | 3 | 0.547″ | 0.873″ | 19.45–19.83 | 19.35–19.84 |
| (285862) 2001 HM48 | 2 | 0.337″ | 0.445″ | 19.54–20.12 | 20.21–20.52 |

### 4.2 Astrometric residuals (observed − Horizons)

* **Mean:** 0.517″ (95% bootstrap CI: **0.296″–0.766″**, 2000 resamples)
* **Median:** 0.445″
* **RMS:** 0.611″
* **95th percentile:** 0.993″
* All 7 matched detections lie within 1.05″ of the authoritative ephemeris.

These residuals confirm that the ideal Gaussian centroid formula alone
underestimates faint-source astrometric error (SNR ≈ 9–14), motivating the
0.35″ systematic floor adopted in the uncertainty model.

### 4.3 Tracklet association performance and ablation

| Metric | Value |
| --- | --- |
| Linear tracklet candidates produced | 3,730 |
| Tracklets matching a Horizons-confirmed known object | **1** |
| Tracklet known-object purity | **0.00027** (0.027%) |
| Recovered objects linked into a tracklet | 1 of 3 ((52035), 3 detections) |

The single confirmed tracklet (`TRK-1849`, detections `[37358, 40226, 43125]`)
has fitted speed **29.73″/h**, residual RMS **0.378″** and reduced χ² **1.62**,
in excellent agreement with Horizons' predicted **29.73″/h**.

**Ablation — minimum detections per tracklet:**

| Minimum detections | Tracklets | Known-object matches | Purity |
| ---: | ---: | ---: | ---: |
| 3 | 3,730 | 1 | 0.00027 |
| 4 | 42 | 0 | 0.00000 |
| 5 | 4 | 0 | 0.00000 |

**Interpretation:** in a dense 0.5° field (~2,860 detections per exposure),
3-point linear association is dominated by chance collinearity of static
stars. Requiring 4+ points suppresses false positives by ~90×, but also loses
the genuine short-arc tracklet because each recovered asteroid had only 2–3
detections inside the cutout. This is the central technical limitation exposed
by ASTRA-001 and motivates the next research question (Section 6).

### 4.4 Numerical validation of ephemeris propagation

| Validation case | Separation from JPL Horizons |
| --- | --- |
| (1) Ceres near SBDB epoch (MJD 60999.5) | 8.0″ |
| (2) Pallas near SBDB epoch | 3.1″ |
| (4) Vesta near SBDB epoch | 3.7″ |
| (1) Ceres at 2018 epoch (8 yr earlier) | 3,534″ (0.98°) |
| (2) Pallas at 2018 epoch | 4,370″ (1.21°) |
| (4) Vesta at 2018 epoch | 1,796″ (0.50°) |

Thus present-epoch two-body elements are accurate near their osculating epoch
but unusable as a tight historical prefilter; the 5° prefilter + Horizons
strategy is empirically justified.

### 4.5 Software verification

`pytest -q`: **23 passed** — gnomonic round-trip (<1 μas), angular separation,
weighted linear fitting, Kepler equation conservation of energy and angular
momentum, Earth–Sun distance, ZTF mask bits, provenance/manifest checksums,
group-split Random Forest, and synthetic orbit-fit recovery.

---

## 5. Limitations

1. **Small ground-truth sample:** only 3 known objects transited the cutout
   with ≥2 detectable epochs; 3/3 completeness is encouraging but has wide
   statistical uncertainty (Wilson 95% interval ≈ 0.44–1.00).
2. **Short arcs:** within-night arcs span ~0.04 day; two-body linear tracklets
   cannot distinguish true orbital curvature over longer baselines.
3. **Low tracklet purity:** naive 3-point association produces thousands of
   chance star alignments in dense fields; no unmatched tracklet may be
   interpreted as an asteroid candidate without further evidence.
4. **Detection depth:** single-exposure ZTF r ≈ 19–21 depending on seeing;
   fainter asteroids are missed. Difference imaging (ZTF `scimrefdiffimg`)
   is a planned sensitivity improvement.
5. **Two-body prefilter:** present-epoch SBDB elements cannot tightly
   prefilter 2018 astrometry; Horizons queries are authoritative but rate-limited.
6. **No discovery claim:** no unmodelled or MPC-unconfirmed object was
   independently validated or submitted.

---

## 6. Next research questions

1. **False-positive reduction:** require 4+ detections, add acceleration/parallax
   terms, and evaluate a Random Forest trained on the 1 confirmed positive and
   realistic negative tracklets (note: severely class-imbalanced; expand
   labelled ground truth across more fields before training).
2. **ASTRA-002 multi-field validation:** repeat on 5–10 Horizons-selected
   fields spanning different ecliptic longitudes and seeing conditions to
   obtain ≥30 recovered known objects for statistically meaningful
   completeness/purity estimates.
3. **Difference-image detection:** compare SEP on science images against
   ZTF reference-subtracted images for faint-object recovery.
4. **Preliminary orbit determination:** extend `astra/orbit/fit_orbit.py` with
   Gauss IOD and Monte Carlo uncertainty propagation; validate against known
   numbered asteroids over multi-week arcs.
