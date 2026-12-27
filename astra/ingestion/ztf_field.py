"""NYENYEZI-002 Phase 2: per-field individual-exposure ingestion and extraction.

Every exposure is processed independently from its own ``sciimg.fits``,
``mskimg.fits`` and ``scimrefdiffimg.fits.fz`` server-side cutout. No co-added
images are used. Timestamps are mid-exposure MJDs from IRSA ``OBSJD + EXPTIME/2``
and every file is recorded in a SHA-256 provenance manifest.
"""

from __future__ import annotations

import json
import logging
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from astra.core.provenance import ObservationRecord
from astra.detection.sep_detector import Detection, extract_sources
from astra.ingestion.ztf import IngestionError, ZTFIngestor
from astra.preprocessing.fits_io import preprocess_exposure
from astra.selection.field_selection import select_cadence_exposures, select_high_cadence_exposures

LOGGER = logging.getLogger(__name__)
PRODUCTS = ("sciimg.fits", "mskimg.fits", "scimrefdiffimg.fits.fz")


def ingest_and_extract_field(
    field: dict[str, Any],
    raw_root: str | Path = "data/raw/nyenyezi002",
    proc_root: str | Path = "data/processed/nyenyezi002",
    cutout_size_arcsec: float = 900.0,
    max_exposures: int = 12,
    download_workers: int = 1,
    jd_min: float = 2458200.0,
    jd_max: float = 2458800.0,
    sci_threshold_sigma: float = 2.5,
    diff_threshold_sigma: float = 3.0,
    astrometric_floor_arcsec: float = 0.35,
    include_existing_raw: bool = False,
    records: list | None = None,
    offline: bool = False,
) -> dict[str, Any]:
    """Download and process all selected individual exposures of one field."""
    fid = int(field["rank"])
    ra, dec = float(field["cutout_ra_deg"]), float(field["cutout_dec_deg"])
    raw_dir = Path(raw_root) / f"field_{fid:02d}"
    proc_dir = Path(proc_root) / f"field_{fid:02d}"
    raw_dir.mkdir(parents=True, exist_ok=True)
    proc_dir.mkdir(parents=True, exist_ok=True)
    ingestor = ZTFIngestor(raw_dir, timeout=(20.0, 180.0), max_retries=6,
                           min_request_interval_s=0.6)
    if records is None:
        records = ingestor.query_metadata(ra, dec, jd_min, jd_max)
    # Keep only the dominant subfield identified in Phase 1, so every cutout
    # shares a common footprint and WCS reference position.
    sub = field["dominant_subfield"]
    f_str, ccd_str, qid_str = sub.split("/")
    key = (int(f_str), int(ccd_str[1:]), int(qid_str[1:]))
    sub_records = [r for r in records if (r.field, r.ccdid, r.qid) == key]
    chosen = sorted(
        select_high_cadence_exposures(sub_records, max_exposures=max_exposures),
        key=lambda r: r.mid_exposure_mjd,
    )
    # Optionally fold in every previously downloaded, manifest-verified
    # exposure of this field (including downloads recovered from .part files)
    # so no authentic archive observation is discarded.
    if include_existing_raw and (raw_dir / "manifest.json").exists():
        manifest = json.loads((raw_dir / "manifest.json").read_text(encoding="utf-8"))
        seen = {r.obsid for r in chosen}
        for entry in manifest.get("records", []):
            meta = entry.get("archive_metadata") or {}
            if not meta or entry.get("obsid") in seen:
                continue
            try:
                key_rec = (int(meta["field"]), int(meta["ccdid"]), int(meta["qid"]))
            except (KeyError, ValueError, TypeError):
                continue
            if key_rec != key:
                continue
            try:
                from astra.core.provenance import ObservationRecord
                rec = ObservationRecord.from_metadata_row(meta, meta.get("source_url", ""))
            except Exception:  # noqa: BLE001 - skip stale manifest entries
                continue
            chosen.append(rec)
            seen.add(rec.obsid)
        chosen.sort(key=lambda r: r.mid_exposure_mjd)
    if len({int(np.floor(r.mid_exposure_mjd - 0.5)) for r in chosen}) < 3:
        chosen = sorted(
            select_cadence_exposures(sub_records, max_exposures=max_exposures),
            key=lambda r: r.mid_exposure_mjd,
        )
    LOGGER.info("Field %02d (%s): %d subfield exposures, selected %d",
                fid, sub, len(sub_records), len(chosen))
    if len(chosen) < 4:
        return {"field_rank": fid, "status": "insufficient_exposures",
                "n_exposures": len(chosen)}

    center = (ra, dec)

    def dl(rec: ObservationRecord, suffix: str):
        return ingestor.download_product(rec, suffix=suffix, center=center,
                                         size_arcsec=cutout_size_arcsec)

    errors = []
    if not offline:
        with ThreadPoolExecutor(max_workers=download_workers) as ex:
            futs = [ex.submit(dl, rec, suffix) for rec in chosen for suffix in PRODUCTS]
            for fut in as_completed(futs):
                try:
                    fut.result()
                except IngestionError as exc:
                    errors.append(str(exc))
                    LOGGER.warning("Download failed: %s", exc)
    else:
        missing = [
            f"{rec.obsid}_{suffix}" for rec in chosen for suffix in PRODUCTS
            if not (raw_dir / f"{rec.obsid}_{suffix}").exists()
        ]
        errors = [f"offline mode: {len(missing)} product(s) not on disk"] if missing else []

    qc_rows: list[dict[str, Any]] = []
    all_dets: list[dict[str, Any]] = []
    for rec in chosen:
        obsid = rec.obsid
        sci = raw_dir / f"{obsid}_sciimg.fits"
        msk = raw_dir / f"{obsid}_mskimg.fits"
        diff = raw_dir / f"{obsid}_scimrefdiffimg.fits.fz"
        if not (sci.exists() and msk.exists()):
            LOGGER.warning("Missing science/mask pair for %s", obsid)
            continue
        try:
            sci_img = preprocess_exposure(
                sci, msk, obsid=obsid, box_size=64, filter_size=4,
                edge_margin_pix=8, cosmic_ray_threshold_sigma=8.0,
            )
        except Exception as exc:
            LOGGER.warning("Science preprocessing failed for %s: %s", obsid, exc)
            continue
        sci_dets = extract_sources(
            sci_img, rec.mid_exposure_mjd, detection_threshold_sigma=sci_threshold_sigma,
            analysis_threshold_sigma=1.5, min_area_pix=2,
            astrometric_floor_arcsec=astrometric_floor_arcsec,
        )
        diff_dets: list[Detection] = []
        diff_rms = np.nan
        if diff.exists():
            try:
                diff_img = preprocess_exposure(
                    diff, msk, obsid=obsid, box_size=64, filter_size=4,
                    edge_margin_pix=8, cosmic_ray_threshold_sigma=8.0,
                    difference_image=True,
                )
                diff_rms = diff_img.global_rms
                diff_dets = extract_sources(
                    diff_img, rec.mid_exposure_mjd,
                    detection_threshold_sigma=diff_threshold_sigma,
                    analysis_threshold_sigma=1.5, min_area_pix=3,
                    astrometric_floor_arcsec=astrometric_floor_arcsec,
                )
            except Exception as exc:
                LOGGER.warning("Difference preprocessing failed for %s: %s", obsid, exc)

        # Science-image coincidence flag for difference-image detections.
        from scipy.spatial import cKDTree
        cosd = float(np.cos(np.radians(np.median([d.dec for d in sci_dets])))) if sci_dets else 1.0
        sci_tree = cKDTree(np.column_stack([
            np.array([d.ra * cosd * 3600.0 for d in sci_dets]),
            np.array([d.dec * 3600.0 for d in sci_dets]),
        ])) if len(sci_dets) >= 4 else None
        diff_counterparts: dict[int, tuple[bool, float]] = {}
        if sci_tree is not None:
            q = np.column_stack([
                np.array([d.ra * cosd * 3600.0 for d in diff_dets]),
                np.array([d.dec * 3600.0 for d in diff_dets]),
            ])
            dists, _ = sci_tree.query(q, k=1)
            diff_counterparts = {j: (float(dists[j]) <= 1.5, float(dists[j])) for j in range(len(diff_dets))}

        for origin, dets in (("sci", sci_dets), ("diff", diff_dets)):
            for j, d in enumerate(dets):
                row = d.to_dict()
                row["origin"] = origin
                if origin == "diff":
                    has_cp, sep_cp = diff_counterparts.get(j, (False, np.nan))
                    row["has_sci_counterpart"] = has_cp
                    row["sci_sep_arcsec"] = sep_cp
                row["field_rank"] = fid
                row["field"] = rec.field
                row["ccdid"] = rec.ccdid
                row["qid"] = rec.qid
                row["filtercode"] = rec.filtercode
                row["seeing"] = rec.seeing
                row["maglimit"] = rec.maglimit
                row["infobits"] = rec.infobits
                row["exptime"] = rec.exptime
                all_dets.append(row)
        qc_rows.append({
            "field_rank": fid, "obsid": obsid, "mid_exposure_mjd": rec.mid_exposure_mjd,
            "filtercode": rec.filtercode, "seeing": rec.seeing, "maglimit": rec.maglimit,
            "airmass": rec.airmass, "moonillf": rec.moonillf, "infobits": rec.infobits,
            "sci_global_rms": sci_img.global_rms, "diff_global_rms": diff_rms,
            "n_sci_detections": len(sci_dets), "n_diff_detections": len(diff_dets),
            "has_diff": diff.exists(),
            **{f"mask_{k}": v for k, v in sci_img.mask_stats.items()},
        })

    det_df = pd.DataFrame(all_dets)
    qc_df = pd.DataFrame(qc_rows)
    det_df.to_csv(proc_dir / "detections.csv", index=False)
    qc_df.to_csv(proc_dir / "image_qc.csv", index=False)
    with (proc_dir / "exposure_metadata.json").open("w", encoding="utf-8") as fh:
        json.dump([r.to_dict() for r in chosen], fh, indent=2)

    summary = {
        "field_rank": fid,
        "status": "ok",
        "ra_deg": ra, "dec_deg": dec, "dominant_subfield": sub,
        "n_exposures": len(qc_df),
        "n_nights": int(len(np.floor(qc_df["mid_exposure_mjd"] - 0.5).unique())) if len(qc_df) else 0,
        "baseline_days": float(qc_df["mid_exposure_mjd"].max() - qc_df["mid_exposure_mjd"].min()) if len(qc_df) else 0.0,
        "n_sci_detections": int((det_df["origin"] == "sci").sum()) if len(det_df) else 0,
        "n_diff_detections": int((det_df["origin"] == "diff").sum()) if len(det_df) else 0,
        "download_errors": errors,
        "raw_dir": str(raw_dir), "proc_dir": str(proc_dir),
    }
    with (proc_dir / "ingestion_summary.json").open("w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    LOGGER.info("Field %02d: %d exposures, %d sci + %d diff detections",
                fid, summary["n_exposures"], summary["n_sci_detections"],
                summary["n_diff_detections"])
    return summary
