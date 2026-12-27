"""NYENYEZI-003 Priority 2: cross-reference the MPC Isolated Tracklet File
with our ZTF detections and test ITF isolated tracklets for cross-epoch
connections.

Inputs (all local, no network):
  data/processed/mpc/itf_near_fields.csv
  data/processed/mpc/itf_i41.csv
  data/processed/nyenyezi002/field_XX/detections.csv

Outputs:
  results/NYENYEZI-003/itf_crossmatch.json
  results/NYENYEZI-003/itf_connections.json
"""

from __future__ import annotations

import csv
import json
import logging
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from astra.tracking.astrometry import angular_separation_arcsec

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
LOGGER = logging.getLogger(__name__)
PROC = Path("data/processed/nyenyezi002")
MPC = Path("data/processed/mpc")
OUT = Path("results/NYENYEZI-003")


def load_itf_csv(path: Path) -> list[dict[str, Any]]:
    rows = []
    with path.open("r", encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            try:
                r["jd"] = float(r["jd"])
                r["ra_deg"] = float(r["ra_deg"])
                r["dec_deg"] = float(r["dec_deg"])
                r["mag"] = float(r["mag"]) if r.get("mag") else np.nan
            except (ValueError, TypeError):
                continue
            rows.append(r)
    return rows


def load_ztf_detections() -> pd.DataFrame:
    frames = []
    for p in sorted(PROC.glob("field_*/detections.csv")):
        df = pd.read_csv(p, keep_default_na=False)
        if "mid_exposure_mjd" not in df.columns:
            continue
        for c in ("mid_exposure_mjd", "ra", "dec", "snr", "mag", "astrometric_sigma_arcsec"):
            df[c] = pd.to_numeric(df[c], errors="coerce")
        df["jd"] = df["mid_exposure_mjd"] + 2400000.5
        df["field_rank"] = int(p.parent.name.split("_")[1])
        frames.append(df)
    return pd.concat(frames, ignore_index=True)


def crossmatch(ztf: pd.DataFrame, itf: list[dict[str, Any]],
               time_sep_s: float = 60.0, angle_sep_arcsec: float = 5.0) -> list[dict[str, Any]]:
    """Exact/near-duplicate MPC CND-style positional cross-match."""
    if not itf:
        return []
    itf_jd = np.array([r["jd"] for r in itf])
    itf_ra = np.array([r["ra_deg"] for r in itf])
    itf_dec = np.array([r["dec_deg"] for r in itf])
    cosd = np.cos(np.radians(np.median(itf_dec)))
    itf_xy = np.column_stack([itf_ra * cosd * 3600.0, itf_dec * 3600.0])
    tree = cKDTree(itf_xy)
    hits = []
    dt_days = time_sep_s / 86400.0
    for row in ztf.itertuples():
        if not np.isfinite(row.jd) or not np.isfinite(row.ra) or not np.isfinite(row.dec):
            continue
        q = np.array([[row.ra * cosd * 3600.0, row.dec * 3600.0]])
        idxs = tree.query_ball_point(q[0], r=angle_sep_arcsec + 2.0)
        if not idxs:
            continue
        idxs = np.asarray(idxs, dtype=int)
        ok = np.abs(itf_jd[idxs] - row.jd) <= dt_days
        idxs = idxs[ok]
        if not len(idxs):
            continue
        seps = np.asarray(angular_separation_arcsec(
            np.full(len(idxs), row.ra), np.full(len(idxs), row.dec),
            itf_ra[idxs], itf_dec[idxs]))
        j = int(np.argmin(seps))
        if seps[j] <= angle_sep_arcsec:
            k = int(idxs[j])
            hits.append({
                "field_rank": int(row.field_rank), "obsid": str(row.obsid),
                "origin": str(row.origin), "jd": float(row.jd),
                "ra_deg": float(row.ra), "dec_deg": float(row.dec),
                "mag": float(row.mag) if np.isfinite(row.mag) else None,
                "itf_packed_desig": itf[k]["packed_desig"],
                "itf_obscode": itf[k]["obscode"],
                "itf_jd": float(itf[k]["jd"]),
                "itf_ra_deg": float(itf[k]["ra_deg"]),
                "itf_dec_deg": float(itf[k]["dec_deg"]),
                "itf_mag": itf[k]["mag"] if np.isfinite(itf[k]["mag"]) else None,
                "dt_s": float((row.jd - itf[k]["jd"]) * 86400.0),
                "sep_arcsec": float(seps[j]),
            })
    return hits


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    ztf = load_ztf_detections()
    near = load_itf_csv(MPC / "itf_near_fields.csv")
    i41 = load_itf_csv(MPC / "itf_i41.csv")
    LOGGER.info("Loaded %d ZTF detections, %d ITF near-field, %d ITF I41 observations",
                len(ztf), len(near), len(i41))

    # Exact/near-duplicate check against all ITF records in our sky/time window.
    near_hits = crossmatch(ztf, near)
    uniq_designations = sorted({h["itf_packed_desig"] for h in near_hits})
    summary = {
        "n_ztf_detections": int(len(ztf)),
        "n_ztf_diff_detections": int((ztf["origin"] == "diff").sum()),
        "n_itf_near_field_observations": len(near),
        "n_itf_i41_observations": len(i41),
        "n_cnd_matches": len(near_hits),
        "n_matched_itf_designations": len(uniq_designations),
        "matched_designations": uniq_designations[:50],
        "n_exact_matches_le_2arcsec_30s": sum(
            1 for h in near_hits if h["sep_arcsec"] <= 2.0 and abs(h["dt_s"]) <= 30.0
        ),
        "cnd_criteria": {"dt_s": 60.0, "sep_arcsec": 5.0},
        "matches": near_hits[:200],
    }
    (OUT / "itf_crossmatch.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "matches"}, indent=2))


if __name__ == "__main__":
    main()
