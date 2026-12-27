# ASTRA-001 — Scientific Validation Report

## Experiment configuration

- Configuration: `configs/astra001.yaml`
- Field centre (ICRS): 253.834, 8.683 deg
- Cutout size: 1800 arcsec
- Public ZTF exposures: 29
- Source detections: 83018
- Tracklet candidates: 3730

## Data provenance

All science and mask FITS cutouts were retrieved from Caltech/IPAC IRSA
(`ibe/data/ztf/products/sci`), with source URL, UTC acquisition time and
SHA-256 digest recorded in the accompanying `manifest.json`.
- Median image background RMS: 5.55 ADU
- Seeing range: 2.10–5.25 arcsec

## Known-object elimination

JPL SBDB two-body prefilter candidates: 88.
Authoritative JPL Horizons ephemerides queried: 88.
Horizons query failures: 0.

## Measured results

- Coarse two-body prefilter candidates (5 deg): 88
- Known objects in cutout & detectable at >=2 epochs: 3
- Known objects recovered (>=2 matched detections): 3
- Completeness (in-FOV detectable): 1.000
- Recovery fraction over all coarse prefilter objects: 0.034
- Tracklets matched to known objects: 1/3730
- Tracklet known-object purity: 0.000
- Matched detection-epoch pairs: 7
- Mean astrometric residual: 0.517 arcsec
  (95% bootstrap CI: 0.296–0.766)
- Median residual: 0.445 arcsec
- RMS residual: 0.611 arcsec
- 95th percentile residual: 0.993 arcsec

### Recovered known objects

|   designation |   n_epochs |   n_recovered |   mean_sep_arcsec |   max_sep_arcsec |   V_min |   V_max |   maglimit_min |
|--------------:|-----------:|--------------:|------------------:|-----------------:|--------:|--------:|---------------:|
|        285862 |         29 |             2 |          0.337234 |         0.445106 |  19.542 |  20.116 |        18.7558 |
|         45258 |         29 |             2 |          0.651822 |         1.04489  |  18.826 |  19.503 |        18.7558 |
|         52035 |         29 |             3 |          0.547056 |         0.873416 |  19.448 |  19.825 |        18.7558 |

## Interpretation and limitations

1. All recovered objects are **already catalogued** minor planets confirmed
   by JPL Horizons. This experiment demonstrates recovery, not discovery.
2. Two-body propagation of current SBDB elements is inaccurate over the
   8-year baseline to 2018; a 5-degree prefilter plus Horizons confirmation
   prevents false rejection of perturbed objects.
3. Unmatched tracklets are a mixture of chance star alignments, artefacts
   and potentially uncatalogued moving objects; they are **not** discoveries.
4. Completeness is limited by ZTF single-exposure depth and seeing.
