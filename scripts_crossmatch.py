"""ASTRA-001 known-object cross-matching against JPL Horizons ephemerides."""

import json
import logging
import time
from pathlib import Path

import numpy as np
import pandas as pd

from astra.tracking.astrometry import angular_separation_arcsec, sky_to_tangent
from astra.validation.crossmatch import CrossmatchError, horizons_ephemerides

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")

proc = Path("data/processed/astra001")
cfg_path = Path("configs/astra001.yaml")
import yaml
cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
cm = cfg["crossmatch"]

rec = pd.read_json("data/raw/astra001/metadata_catalog.json")
det = pd.read_csv(proc / "detections.csv")
cand = pd.read_csv(proc / "sbdb_prefilter_5deg.csv")
mjds = rec["mid_exposure_mjd"].to_numpy()
obsids = rec["obsid"].tolist()
cache_dir = cm["horizons_cache_dir"]
match_radius = cm["match_radius_arcsec"]

# Index detections by exposure for fast nearest-neighbour lookup.
by_exp = {oid: g for oid, g in det.groupby("obsid")}
recovery_rows = []
ephemeris_store = {}
t0 = time.time()
for _, row in cand.iterrows():
    desig = str(row["pdes"])
    try:
        eph = horizons_ephemerides(desig, mjds, cache_dir=cache_dir)
    except CrossmatchError as exc:
        logging.warning("Horizons failure for %s: %s", desig, exc)
        continue
    ephemeris_store[desig] = eph.to_dict("records")
    for k, oid in enumerate(obsids):
        g = by_exp.get(oid)
        maglimit = float(rec.loc[k, "maglimit"]) if np.isfinite(rec.loc[k, "maglimit"]) else np.nan
        V = float(eph.loc[k, "V"])
        row_out = {
            "designation": desig,
            "full_name": row["full_name"],
            "obsid": oid,
            "mid_exposure_mjd": mjds[k],
            "filtercode": rec.loc[k, "filtercode"],
            "maglimit": maglimit,
            "V_horizons": V,
            "pred_ra": float(eph.loc[k, "RA"]),
            "pred_dec": float(eph.loc[k, "DEC"]),
            "pred_RA_rate_arcsec_h": float(eph.loc[k, "RA_rate"]),
            "pred_DEC_rate_arcsec_h": float(eph.loc[k, "DEC_rate"]),
            "matched": False,
            "sep_arcsec": np.nan,
            "snr": np.nan,
            "mag": np.nan,
            "sigma_arcsec": np.nan,
        }
        if g is not None and len(g) > 0:
            sep = np.asarray(angular_separation_arcsec(
                g["ra"].to_numpy(), g["dec"].to_numpy(),
                row_out["pred_ra"], row_out["pred_dec"],
            ))
            idx = int(np.argmin(sep))
            if sep[idx] <= match_radius:
                best = g.iloc[idx]
                row_out.update({
                    "matched": True,
                    "sep_arcsec": float(sep[idx]),
                    "snr": float(best["snr"]),
                    "mag": float(best["mag"]) if np.isfinite(best["mag"]) else np.nan,
                    "sigma_arcsec": float(best["astrometric_sigma_arcsec"]),
                    "det_idx": int(best.name),
                })
        recovery_rows.append(row_out)

rec_df = pd.DataFrame(recovery_rows)
rec_df.to_csv(proc / "horizons_recovery.csv", index=False)
with (proc / "horizons_ephemerides.json").open("w", encoding="utf-8") as fh:
    json.dump(ephemeris_store, fh, indent=2)

summary = rec_df.groupby(["designation", "full_name"]).agg(
    n_epochs=("matched", "size"),
    n_recovered=("matched", "sum"),
    mean_sep_arcsec=("sep_arcsec", "mean"),
    max_sep_arcsec=("sep_arcsec", "max"),
    V_min=("V_horizons", "min"),
    V_max=("V_horizons", "max"),
    maglimit_min=("maglimit", "min"),
    maglimit_max=("maglimit", "max"),
).reset_index()
summary.to_csv(proc / "recovery_summary.csv", index=False)
print(f"Horizons queries complete in {time.time()-t0:.1f}s", flush=True)
print(summary.to_string(index=False), flush=True)
