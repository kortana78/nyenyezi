"""Generate the Google Colab notebook for ASTRA-001 (CPU-only)."""

import nbformat as nbf

nb = nbf.v4.new_notebook()
cells = []

cells.append(nbf.v4.new_markdown_cell(
"""# ASTRA-001 — Recovery of Known Asteroids from Public ZTF Observations

**ASTRA FINDER** — Founder and research lead: Isaac Kaimfa.

This notebook runs the smallest scientifically valid ASTRA FINDER experiment on
**authentic public ZTF science-image cutouts** from Caltech/IPAC IRSA. No GPU is
required. Every FITS product is logged with its source URL and SHA-256 digest.

Scientific objective: demonstrate recovery of *catalogued* moving objects,
quantify completeness, false positives and astrometric residuals against JPL
Horizons ephemerides, and document limitations honestly. No discovery is claimed.
"""
))

cells.append(nbf.v4.new_code_cell(
"""# 1. Environment (Google Colab / CPU only)
import os, sys, subprocess, time
from pathlib import Path

IN_COLAB = 'google.colab' in sys.modules
if IN_COLAB:
    # Clone or upload the astra-finder repository into /content/astra-finder
    repo = Path('/content/astra-finder')
    if not repo.exists():
        print('Please upload/clone the ASTRA FINDER repository to /content/astra-finder')
    os.chdir(repo)

print('Working directory:', os.getcwd())
!pip -q install -r requirements.txt
import numpy, scipy, pandas, astropy, astroquery, sep, sklearn
print('astropy', astropy.__version__, 'sep', sep.__version__, 'astroquery', astroquery.__version__)
"""
))

cells.append(nbf.v4.new_code_cell(
"""# 2. Load experiment configuration
from astra.core.config import load_config

cfg = load_config('configs/astra001.yaml')
print('Experiment:', cfg['experiment']['id'], '-', cfg['experiment']['title'])
print('Field centre (ICRS deg):', cfg['ingestion']['ra_deg'], cfg['ingestion']['dec_deg'])
print('Cutout size (arcsec):', cfg['ingestion']['cutout_size_arcsec'])
"""
))

cells.append(nbf.v4.new_code_cell(
"""# 3. Ingest public ZTF cutouts and metadata (resumable, with provenance)
from astra.ingestion.ztf import ZTFIngestor

ing = cfg['ingestion']
ingestor = ZTFIngestor(
    raw_dir=ing['raw_dir'],
    timeout=tuple(ing['request_timeout_s']),
    max_retries=ing['max_retries'],
    backoff_base_s=ing['backoff_base_s'],
    min_request_interval_s=ing['min_request_interval_s'],
)
records, downloads = ingestor.ingest_field(
    ra_deg=ing['ra_deg'], dec_deg=ing['dec_deg'],
    obsjd_min=ing['obsjd_min'], obsjd_max=ing['obsjd_max'],
    max_infobits=ing['max_infobits'],
    cutout_size_arcsec=ing['cutout_size_arcsec'],
    products=ing['products'],
)
print('Exposures:', len(records), '| Products downloaded/cached:', len(downloads))
print('Manifest entries:', len(ingestor.manifest.records))
"""
))

cells.append(nbf.v4.new_code_cell(
"""# 4. Inspect one FITS cutout and its metadata
from astra.preprocessing.fits_io import preprocess_exposure

sample = records[0]
sci = Path(ing['raw_dir']) / f'{sample.obsid}_sciimg.fits'
msk = Path(ing['raw_dir']) / f'{sample.obsid}_mskimg.fits'
image = preprocess_exposure(sci, msk, obsid=sample.obsid)
print('Shape:', image.data.shape, '| Background RMS:', round(image.global_rms, 2), 'ADU')
print('Filter:', image.header['FILTER'], '| OBSJD:', image.header['OBSJD'],
      '| EXPTIME:', image.header['EXPTIME'], 's | MAGZP:', image.header.get('MAGZP'))
print('Mask statistics:', image.mask_stats)
"""
))

cells.append(nbf.v4.new_code_cell(
"""# 5. Source extraction, astrometry and tracklet association
import json
import pandas as pd
from astra.detection.sep_detector import extract_sources
from astra.tracking.tracklet import find_tracklets

det_cfg, pre_cfg, trk_cfg = cfg['detection'], cfg['preprocessing'], cfg['tracking']
all_dets, qc_rows = [], []
for rec in records:
    sci = Path(ing['raw_dir']) / f"{rec['obsid']}_sciimg.fits"
    msk = Path(ing['raw_dir']) / f"{rec['obsid']}_mskimg.fits"
    if not (sci.exists() and msk.exists()):
        continue
    im = preprocess_exposure(
        sci, msk, obsid=rec['obsid'],
        box_size=pre_cfg['background_box_size'],
        filter_size=pre_cfg['background_filter_size'],
        saturation_threshold=pre_cfg['saturation_threshold'],
        edge_margin_pix=pre_cfg['edge_margin_pix'],
    )
    dets = extract_sources(
        im, mid_exposure_mjd=rec['mid_exposure_mjd'],
        detection_threshold_sigma=det_cfg['detection_threshold_sigma'],
        analysis_threshold_sigma=det_cfg['analysis_threshold_sigma'],
        min_area_pix=det_cfg['min_area_pix'],
        min_fwhm_pix=det_cfg['min_fwhm_pix'], max_fwhm_pix=det_cfg['max_fwhm_pix'],
        astrometric_floor_arcsec=det_cfg['astrometric_floor_arcsec'],
    )
    all_dets.extend(d.to_dict() for d in dets)
    qc_rows.append({'obsid': rec['obsid'], 'rms': im.global_rms, 'n_det': len(dets)})

det_df = pd.DataFrame(all_dets)
print('Detections:', len(det_df))
tracklets = find_tracklets(
    det_df.to_dict('records'),
    tolerance_arcsec=trk_cfg['ransac_tolerance_arcsec'],
    min_observations=trk_cfg['min_observations_per_tracklet'],
    max_residual_rms_arcsec=trk_cfg['max_residual_rms_arcsec'],
    chi2_dof_max=trk_cfg['chi2_dof_max'],
    min_speed_deg_per_day=trk_cfg['min_angular_speed_deg_per_day'],
    max_speed_deg_per_day=trk_cfg['max_angular_speed_deg_per_day'],
    association_sigma=trk_cfg['association_sigma'],
    min_time_baseline_hours=trk_cfg['min_time_baseline_hours'],
    max_time_baseline_days=trk_cfg['max_time_baseline_days'],
    seed=cfg['experiment']['seed'],
)
print('Tracklet candidates:', len(tracklets))
"""
))

cells.append(nbf.v4.new_code_cell(
"""# 6. Fetch JPL SBDB osculating elements (182,988 asteroids with H < 16)
import json, os, urllib.parse, requests
from pathlib import Path

sbdb_path = Path(cfg['crossmatch']['sbdb_elements_path'])
if not sbdb_path.exists():
    sbdb_path.parent.mkdir(parents=True, exist_ok=True)
    cdata = urllib.parse.quote(json.dumps({'AND': ['H|LT|16']}, separators=(',', ':')))
    url = ('https://ssd-api.jpl.nasa.gov/sbdb_query.api?'
           'fields=pdes,full_name,a,e,i,om,w,ma,epoch,H,condition_code&'
           f'sb-kind=a&sb-cdata={cdata}&full-prec=1')
    r = requests.get(url, timeout=(15, 240))
    r.raise_for_status()
    sbdb_path.write_bytes(r.content)
print('SBDB elements:', sbdb_path, f'({sbdb_path.stat().st_size / 1e6:.1f} MB)')
"""
))

cells.append(nbf.v4.new_code_cell(
"""# 7. Known-object elimination: JPL SBDB prefilter + JPL Horizons confirmation
# Produces horizons_recovery.csv, recovery_summary.csv and validation_metrics.json.
!python scripts_validate_field.py --config configs/astra001.yaml

import json
report = json.load(open('data/processed/astra001/validation_metrics.json'))
print(json.dumps(report, indent=2)[:4000])
"""
))

cells.append(nbf.v4.new_code_cell(
"""# 8. Diagnostics: recovered objects and astrometric residuals
import matplotlib.pyplot as plt
import pandas as pd

recov = pd.read_csv('data/processed/astra001/horizons_recovery.csv')
matched = recov[recov['matched']]
print('Matched detections:', len(matched))
if len(matched):
    plt.figure(figsize=(7, 4))
    plt.hist(matched['sep_arcsec'], bins=20, color='steelblue', edgecolor='black')
    plt.xlabel('Observed − Horizons separation (arcsec)')
    plt.ylabel('Detections')
    plt.title('ASTRA-001 astrometric residuals')
    plt.tight_layout()
    plt.show()
"""
))

cells.append(nbf.v4.new_markdown_cell(
"""## Interpretation and limitations

* A recovered object is a **known** minor planet confirmed by authoritative JPL
  Horizons ephemerides — not a discovery.
* Two-body propagation of present-epoch SBDB elements accumulates multi-year
  planetary perturbations; the 5-degree prefilter prevents false rejection,
  and Horizons supplies the authoritative positions.
* Detection completeness is limited by ZTF image depth (r ≈ 20–21) and seeing;
  faint asteroids near the limit are only intermittently detected.
* See `docs/validation_report.md` and `docs/research_log.md` for measured
  results, ablations and documented failures.
"""
))

nb["cells"] = cells
nb["metadata"] = {
    "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
    "language_info": {"name": "python", "version": "3.11"},
}
nbf.write(nb, "notebooks/ASTRA-001.ipynb")
print("Wrote notebooks/ASTRA-001.ipynb")
