"""ASTRA-001 core pipeline: preprocess -> detect -> associate tracklets."""

import argparse
import json
import logging
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from astra.core.config import get_section, load_config
from astra.detection.sep_detector import extract_sources
from astra.preprocessing.fits_io import preprocess_exposure
from astra.tracking.tracklet import find_tracklets

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")

parser = argparse.ArgumentParser()
parser.add_argument("--config", default="configs/astra001.yaml")
parser.add_argument("--out-dir", default=None)
args = parser.parse_args()

cfg = load_config(args.config)
ing = get_section(cfg, "ingestion")
pre = get_section(cfg, "preprocessing")
det_cfg = get_section(cfg, "detection")
trk = get_section(cfg, "tracking")

raw_dir = Path(ing["raw_dir"])
proc_dir = Path(args.out_dir or ("data/processed/astra001" if cfg["experiment"]["id"] == "ASTRA-001" else "data/processed/astra001_pilot"))
proc_dir.mkdir(parents=True, exist_ok=True)

with (raw_dir / "metadata_catalog.json").open("r", encoding="utf-8") as fh:
    records = json.load(fh)

all_detections = []
qc_summary = []
t0 = time.time()
for rec in records:
    obsid = rec["obsid"]
    sci = raw_dir / f"{obsid}_sciimg.fits"
    msk = raw_dir / f"{obsid}_mskimg.fits"
    if not (sci.exists() and msk.exists()):
        logging.warning("Missing FITS pair for %s", obsid)
        continue
    image = preprocess_exposure(
        sci, msk, obsid=obsid,
        box_size=pre["background_box_size"],
        filter_size=pre["background_filter_size"],
        saturation_threshold=pre["saturation_threshold"],
        edge_margin_pix=pre["edge_margin_pix"],
        cosmic_ray_threshold_sigma=pre.get("cosmic_ray_threshold_sigma"),
    )
    dets = extract_sources(
        image, mid_exposure_mjd=rec["mid_exposure_mjd"],
        detection_threshold_sigma=det_cfg["detection_threshold_sigma"],
        analysis_threshold_sigma=det_cfg["analysis_threshold_sigma"],
        min_area_pix=det_cfg["min_area_pix"],
        deblend_nthresh=det_cfg["deblend_nthresh"],
        deblend_cont=det_cfg["deblend_cont"],
        min_fwhm_pix=det_cfg["min_fwhm_pix"],
        max_fwhm_pix=det_cfg["max_fwhm_pix"],
        astrometric_floor_arcsec=det_cfg["astrometric_floor_arcsec"],
    )
    all_detections.extend(d.to_dict() for d in dets)
    qc_summary.append({
        "obsid": obsid,
        "mid_exposure_mjd": rec["mid_exposure_mjd"],
        "filtercode": rec["filtercode"],
        "seeing": rec["seeing"],
        "maglimit": rec["maglimit"],
        "global_rms": image.global_rms,
        "n_detections": len(dets),
        **{f"mask_{k}": v for k, v in image.mask_stats.items()},
    })

det_df = pd.DataFrame(all_detections)
det_df.to_csv(proc_dir / "detections.csv", index=False)
pd.DataFrame(qc_summary).to_csv(proc_dir / "image_qc.csv", index=False)
print(f"Extracted {len(det_df)} detections from {len(qc_summary)} exposures in {time.time()-t0:.1f}s", flush=True)

# Tracklet association over all exposures (max baseline 2 days implies
# within-night and adjacent-night linking only).
records_by_id = {r["obsid"]: r for r in records}
detections = det_df.to_dict("records")
tracklets = find_tracklets(
    detections,
    ransac_iterations=trk["ransac_iterations"],
    tolerance_arcsec=trk["ransac_tolerance_arcsec"],
    min_observations=trk["min_observations_per_tracklet"],
    max_residual_rms_arcsec=trk["max_residual_rms_arcsec"],
    chi2_dof_max=trk["chi2_dof_max"],
    min_speed_deg_per_day=trk["min_angular_speed_deg_per_day"],
    max_speed_deg_per_day=trk["max_angular_speed_deg_per_day"],
    association_sigma=trk["association_sigma"],
    min_time_baseline_hours=trk["min_time_baseline_hours"],
    max_time_baseline_days=trk["max_time_baseline_days"],
    seed=cfg["experiment"]["seed"],
)
with (proc_dir / "tracklets.json").open("w", encoding="utf-8") as fh:
    json.dump([t.to_dict() for t in tracklets], fh, indent=2)
print(f"Found {len(tracklets)} tracklet candidates", flush=True)
for t in tracklets:
    print(
        f"  {t.tracklet_id}: n={len(t.mjds)} obs={len(set(t.obsids))} "
        f"speed={t.fit.speed_arcsec_per_hour:.2f}\"/h "
        f"PA={t.fit.position_angle_deg:.1f} rms={t.fit.residual_rms_arcsec:.2f}\" "
        f"chi2/dof={t.fit.chi2/t.fit.dof:.2f}",
        flush=True,
    )
