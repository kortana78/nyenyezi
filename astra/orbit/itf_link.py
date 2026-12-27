"""NYENYEZI-003: ITF-only orbit-first tracklet catalogue and cross-night linking.

Builds same-night tracklets from the complete MPC Isolated Tracklet File and
searches for multi-night orbital linkages using admissible-region range
seeds, two-body preliminary orbit determination, uncertainty-aware
association, and local SBDB H<=20 known-object elimination.

All processing is offline on the already-downloaded ITF.
"""

from __future__ import annotations

import gzip
import json
import logging
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from astra.ingestion.mpc_itf import parse_obs80_line
from astra.orbit.admissible_region import observer_state, propagate_hypotheses, AdmissibleHypothesis
from astra.tracking.astrometry import angular_separation_arcsec
from astra.tracking.cross_night import solve_cross_night_orbit
from astra.orbit.kepler import predict_topocentric

LOGGER = logging.getLogger(__name__)


def build_itf_tracklets(
    itf_path: str | Path = "data/raw/mpc/itf.txt.gz",
    out_path: str | Path = "data/processed/mpc/itf_tracklets_2018_2019.npz",
    jd_min: float = 2458150.0,
    jd_max: float = 2458850.0,
    min_mag: float = 15.0,
    max_mag: float = 23.0,
    min_obs: int = 2,
    max_rms_arcsec: float = 0.6,
    min_speed_deg_day: float = 0.02,
    max_speed_deg_day: float = 2.0,
) -> dict[str, Any]:
    """Stream the ITF and compute a clean same-night tracklet catalogue."""
    groups: dict[tuple[str, str, int], list[tuple[float, float, float, float, str]]] = defaultdict(list)
    n_lines = 0
    with gzip.open(itf_path, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            n_lines += 1
            r = parse_obs80_line(line)
            if r is None or not (jd_min <= r["jd"] <= jd_max):
                continue
            if r["obs_type"] not in ("C", "B", "c", ""):
                continue
            if r["mag"] is None or not (min_mag <= r["mag"] <= max_mag):
                continue
            if r["obscode"] not in ("F51", "F52", "G96", "T09", "V00", "705", "691",
                                    "309", "703", "644", "699", "568", "695", "I41",
                                    "W84", "C51", "J43", "950", "X05", "O18"):
                continue
            night = int(np.floor(r["jd"] - 0.5))
            groups[(r["packed_desig"], r["obscode"], night)].append(
                (r["jd"], r["ra_deg"], r["dec_deg"], r["mag"], r["raw"])
            )
    LOGGER.info("ITF stream: %d lines, %d same-night groups", n_lines, len(groups))

    rows = []
    meta: list[tuple[str, str]] = []
    raw_by_idx: dict[int, list[str]] = {}
    for (desig, obscode, night), obs in groups.items():
        if len(obs) < min_obs:
            continue
        obs.sort(key=lambda x: x[0])
        jd = np.array([o[0] for o in obs])
        if jd[-1] - jd[0] > 0.15:
            continue
        ra = np.array([o[1] for o in obs])
        dec = np.array([o[2] for o in obs])
        ra0, dec0 = float(np.mean(ra)), float(np.mean(dec))
        cosd = max(np.cos(np.radians(dec0)), 0.1)
        x = (ra - ra0) * cosd * 3600.0
        y = (dec - dec0) * 3600.0
        t = (jd - np.mean(jd)) * 86400.0
        if np.ptp(t) < 60.0:
            continue
        A = np.column_stack([t, np.ones_like(t)])
        bx = np.linalg.lstsq(A, x, rcond=None)[0]
        by = np.linalg.lstsq(A, y, rcond=None)[0]
        rms = float(np.sqrt(np.mean((x - A @ bx) ** 2 + (y - A @ by) ** 2)))
        vr = float(bx[0] * 86400.0 / 3600.0 / cosd)  # deg/day in RA
        vd = float(by[0] * 86400.0 / 3600.0)         # deg/day in Dec
        speed = float(np.hypot(vr * cosd, vd))
        if not (min_speed_deg_day <= speed <= max_speed_deg_day):
            continue
        if rms > max_rms_arcsec or (len(obs) >= 3 and rms > 0.35):
            continue
        idx = len(rows)
        rows.append((
            ra0, dec0, float(np.mean(jd)), vr, vd, speed, rms,
            float(np.mean([o[3] for o in obs])), len(obs), night,
            ra[0], dec[0], jd[0], ra[-1], dec[-1], jd[-1],
        ))
        raw_by_idx[idx] = [o[4] for o in obs]
        meta.append((desig, obscode))

    arr = np.array(rows, dtype=np.float64)
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        out, data=arr,
        desig=np.array([m[0] for m in meta]),
        obscode=np.array([m[1] for m in meta]),
    )
    # Save provenance raw obs80 lines for a lightweight index (compressed).
    import pickle
    with gzip.open(str(out) + ".raw.pkl.gz", "wb") as fh:
        pickle.dump(raw_by_idx, fh, protocol=4)
    return {
        "n_lines": n_lines, "n_groups": len(groups), "n_tracklets": len(rows),
        "n_tracklets_3plus": int((arr[:, 8] >= 3).sum()),
        "jd_range": [float(arr[:, 2].min()), float(arr[:, 2].max())],
        "median_rms_arcsec": float(np.median(arr[:, 6])),
        "median_speed_deg_day": float(np.median(arr[:, 5])),
        "out": str(out),
    }


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    print(json.dumps(build_itf_tracklets(), indent=2))
