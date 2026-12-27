"""ASTRA-001 scientific validation: prefilter -> Horizons -> recovery -> metrics.

Usage:
    python scripts_validate_field.py --config configs/astra001.yaml
"""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd

from astra.core.config import get_section, load_config
from astra.tracking.astrometry import angular_separation_arcsec
from astra.validation.crossmatch import (
    CrossmatchError,
    horizons_ephemerides,
    load_sbdb_elements,
    prefilter_sbdb,
)
from astra.validation.metrics import compute_recovery_metrics

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="configs/astra001.yaml")
    parser.add_argument("--out-dir", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    ing = get_section(cfg, "ingestion")
    cm = get_section(cfg, "crossmatch")
    proc = Path(args.out_dir or ("data/processed/astra001" if cfg["experiment"]["id"] == "ASTRA-001" else "data/processed/astra001_pilot"))
    raw = Path(ing["raw_dir"])
    proc.mkdir(parents=True, exist_ok=True)
    cache_dir = Path(cm["horizons_cache_dir"])

    rec = pd.read_json(raw / "metadata_catalog.json")
    det = pd.read_csv(proc / "detections.csv")
    with (proc / "tracklets.json").open("r", encoding="utf-8") as fh:
        tracklets = json.load(fh)
    mjds = rec["mid_exposure_mjd"].to_numpy()
    obsids = rec["obsid"].tolist()
    by_exp = {oid: g for oid, g in det.groupby("obsid")}

    # 1. Coarse two-body prefilter over all JPL SBDB asteroid elements.
    elements = load_sbdb_elements(cm["sbdb_elements_path"])
    candidates = prefilter_sbdb(
        elements, mjds, ing["ra_deg"], ing["dec_deg"],
        radius_deg=cm["prefilter_radius_deg"],
    )
    candidates.to_csv(proc / "sbdb_prefilter.csv", index=False)
    logging.info("Two-body prefilter: %d candidate known objects", len(candidates))

    # 2. Authoritative Horizons ephemerides at exact mid-exposure times.
    ephemeris_store = {}
    failures = []
    for _, row in candidates.iterrows():
        desig = str(row["pdes"])
        try:
            eph = horizons_ephemerides(desig, mjds, cache_dir=cache_dir)
            ephemeris_store[desig] = eph.to_dict("records")
        except CrossmatchError as exc:
            failures.append({"designation": desig, "error": str(exc)})
    with (proc / "horizons_ephemerides.json").open("w", encoding="utf-8") as fh:
        json.dump(ephemeris_store, fh, indent=2)
    logging.info("Horizons ephemerides: %d objects, %d failures", len(ephemeris_store), len(failures))

    # 3. Detection-level recovery against predicted positions.
    match_radius = float(cm["match_radius_arcsec"])
    rows = []
    for desig, eph_list in ephemeris_store.items():
        eph = pd.DataFrame(eph_list)
        for k, oid in enumerate(obsids):
            V = float(eph.loc[k, "V"])
            pred_ra, pred_dec = float(eph.loc[k, "RA"]), float(eph.loc[k, "DEC"])
            rec_row = {
                "designation": desig,
                "obsid": oid,
                "mid_exposure_mjd": mjds[k],
                "filtercode": rec.loc[k, "filtercode"],
                "maglimit": float(rec.loc[k, "maglimit"]),
                "V_horizons": V,
                "pred_ra": pred_ra,
                "pred_dec": pred_dec,
                "pred_RA_rate_arcsec_h": float(eph.loc[k, "RA_rate"]),
                "pred_DEC_rate_arcsec_h": float(eph.loc[k, "DEC_rate"]),
                "matched": False,
                "sep_arcsec": np.nan,
                "snr": np.nan,
                "mag": np.nan,
                "sigma_arcsec": np.nan,
                "det_idx": -1,
            }
            g = by_exp.get(oid)
            if g is not None and len(g) > 0:
                sep = np.asarray(angular_separation_arcsec(
                    g["ra"].to_numpy(), g["dec"].to_numpy(), pred_ra, pred_dec
                ))
                idx = int(np.argmin(sep))
                if sep[idx] <= match_radius:
                    best = g.iloc[idx]
                    rec_row.update({
                        "matched": True,
                        "sep_arcsec": float(sep[idx]),
                        "snr": float(best["snr"]),
                        "mag": float(best["mag"]) if np.isfinite(best["mag"]) else np.nan,
                        "sigma_arcsec": float(best["astrometric_sigma_arcsec"]),
                        "det_idx": int(best.name),
                    })
            rows.append(rec_row)
    recovery = pd.DataFrame(rows)
    recovery.to_csv(proc / "horizons_recovery.csv", index=False)

    # 4. Tracklet-level association (consistency across all detections).
    for trk in tracklets:
        trk["crossmatch"] = None
        trk["status"] = "unmatched_candidate"
        matched_desigs = recovery.loc[
            recovery["matched"] & recovery["det_idx"].isin(trk["detection_indices"]), "designation"
        ].value_counts()
        if len(matched_desigs) > 0:
            desig = str(matched_desigs.index[0])
            n_match = int(matched_desigs.iloc[0])
            if n_match >= 2:
                sub = recovery[(recovery["designation"] == desig) & (recovery["matched"])]
                trk["crossmatch"] = {
                    "designation": desig,
                    "n_matched_detections": n_match,
                    "mean_sep_arcsec": float(sub.loc[sub["det_idx"].isin(trk["detection_indices"]), "sep_arcsec"].mean()),
                }
                trk["status"] = "known_object_match"
    with (proc / "tracklets_matched.json").open("w", encoding="utf-8") as fh:
        json.dump(tracklets, fh, indent=2)

    summary = recovery.groupby("designation").agg(
        n_epochs=("matched", "size"),
        n_recovered=("matched", "sum"),
        mean_sep_arcsec=("sep_arcsec", "mean"),
        max_sep_arcsec=("sep_arcsec", "max"),
        V_min=("V_horizons", "min"),
        V_max=("V_horizons", "max"),
        maglimit_min=("maglimit", "min"),
    ).reset_index()
    summary.to_csv(proc / "recovery_summary.csv", index=False)

    metrics = compute_recovery_metrics(
        n_exposures=len(rec), n_detections=len(det),
        recovery=recovery, tracklets=tracklets,
        ra0_deg=float(ing["ra_deg"]), dec0_deg=float(ing["dec_deg"]),
        cutout_radius_deg=float(ing["cutout_size_arcsec"]) / 7200.0,
    )
    report = {
        "experiment_id": cfg["experiment"]["id"],
        "config": args.config,
        "field_center_deg": [ing["ra_deg"], ing["dec_deg"]],
        "cutout_size_arcsec": ing["cutout_size_arcsec"],
        "n_sbdb_candidates": int(len(candidates)),
        "n_horizons_ephemerides": len(ephemeris_store),
        "horizons_failures": failures,
        "metrics": metrics.__dict__,
        "recovered_objects": summary[summary["n_recovered"] >= 2].to_dict("records"),
    }
    def _json_safe(obj):
        if isinstance(obj, dict):
            return {k: _json_safe(v) for k, v in obj.items()}
        if isinstance(obj, (list, tuple)):
            return [_json_safe(v) for v in obj]
        if isinstance(obj, (float, np.floating)) and not np.isfinite(obj):
            return None
        return obj

    with (proc / "validation_metrics.json").open("w", encoding="utf-8") as fh:
        json.dump(_json_safe(report), fh, indent=2, default=str)
    print(json.dumps(report, indent=2, default=str), flush=True)


if __name__ == "__main__":
    main()
