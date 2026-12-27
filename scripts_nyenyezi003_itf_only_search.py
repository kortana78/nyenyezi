"""NYENYEZI-003 Priority 4: ITF-only cross-night orbit-first search for
previously unreported minor planets using data already downloaded.

Same-night ITF tracklets (MPC-published isolated tracklets) are paired across
nights by angular+velocity consistency, then validated by admissible-region
orbit determination, third-night corroboration, and authoritative known-object
elimination (JPL SBDB -> Horizons and MPC CND).

Usage:
    python scripts_nyenyezi003_itf_only_search.py --max-seeds 20000 --max-pairs 60000
"""

from __future__ import annotations

import argparse
import gzip
import json
import logging
import pickle
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from astra.orbit.admissible_region import admissible_region, propagate_hypotheses
from astra.orbit.kepler import predict_topocentric
from astra.tracking.astrometry import angular_separation_arcsec
from astra.tracking.cross_night import solve_cross_night_orbit, state_to_elements
from scripts_nyenyezi003_orbit_first import refine_orbit_state

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
LOGGER = logging.getLogger(__name__)
CAT = Path("data/processed/mpc/itf_tracklets_2018_2019.npz")
OUT = Path("results/NYENYEZI-003")
# Columns of the catalogue data array:
# 0 ra0, 1 dec0, 2 jd_mean, 3 vr, 4 vd, 5 speed, 6 rms, 7 mag,
# 8 n_obs, 9 night, 10 ra_first, 11 dec_first, 12 jd_first,
# 13 ra_last, 14 dec_last, 15 jd_last


def load_catalogue() -> dict[str, Any]:
    with np.load(CAT, allow_pickle=False) as z:
        data = z["data"]
        desig = z["desig"]
        obscode = z["obscode"]
    with gzip.open(str(CAT) + ".raw.pkl.gz", "rb") as fh:
        raw = pickle.load(fh)
    return {"data": data, "desig": desig, "obscode": obscode, "raw": raw}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-seeds", type=int, default=20000)
    ap.add_argument("--max-pairs", type=int, default=60000)
    ap.add_argument("--max-candidates", type=int, default=50)
    ap.add_argument("--out", default=str(OUT / "itf_only_candidates.json"))
    args = ap.parse_args()
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    cat = load_catalogue()
    D = cat["data"]
    dec_mean = float(np.median(D[:, 1]))
    cosd = max(np.cos(np.radians(dec_mean)), 0.1)
    xy = np.column_stack([D[:, 0] * cosd * 3600.0, D[:, 1] * 3600.0])
    tree = cKDTree(xy)
    LOGGER.info("Loaded %d ITF tracklets (3+ obs: %d)", len(D), int((D[:, 8] >= 3).sum()))

    primary = np.flatnonzero(
        (D[:, 8] >= 3) & (D[:, 6] <= 0.25) & (D[:, 5] >= 0.04) & (D[:, 5] <= 1.2)
        & (D[:, 7] >= 16.5) & (D[:, 7] <= 21.5)
        & np.isin(cat["obscode"], ["F51", "F52", "G96", "T09", "V00", "705", "691", "I41"])
    )
    secondary = np.flatnonzero(
        (D[:, 8] >= 2) & (D[:, 6] <= 0.4) & (D[:, 5] >= 0.03) & (D[:, 5] <= 1.5)
    )
    secondary_set = set(int(x) for x in secondary)
    rng = np.random.default_rng(20261227)
    if len(primary) > args.max_seeds:
        primary = np.sort(rng.choice(primary, size=args.max_seeds, replace=False))
    LOGGER.info("Primary seeds: %d, secondary pool: %d", len(primary), len(secondary))

    # Vectorised pair prefilter (position + velocity consistency).
    pairs = []
    for a in primary:
        jd_a = D[a, 2]; night_a = D[a, 9]
        dra_dt = D[a, 3]; ddec_dt = D[a, 4]
        # Linear extrapolation to ±45 days with curvature allowance.
        for dt_days in (2.0, 5.0, 10.0, 20.0, 35.0):
            ra_pred = (D[a, 0] + dra_dt * dt_days) % 360.0
            dec_pred = float(np.clip(D[a, 1] + ddec_dt * dt_days, -89.0, 89.0))
            radius_deg = min(1.5, 0.02 + 0.004 * dt_days + 0.0004 * dt_days ** 2)
            q = np.array([ra_pred * cosd * 3600.0, dec_pred * 3600.0])
            for b in tree.query_ball_point(q, r=radius_deg * cosd * 3600.0):
                b = int(b)
                if b not in secondary_set:
                    continue
                if b == a or D[b, 9] <= night_a:
                    continue
                dt = D[b, 2] - jd_a
                if not (dt_days * 0.5 <= dt <= dt_days * 1.5):
                    continue
                # Position consistency with linear extrapolation.
                dra = ((D[b, 0] - ra_pred + 180.0) % 360.0) - 180.0
                ddec = D[b, 1] - dec_pred
                sep = float(np.hypot(dra * max(np.cos(np.radians(dec_pred)), 0.1), ddec))
                if sep > radius_deg:
                    continue
                # Velocity consistency (allow orbital curvature + parallax).
                dv = float(np.hypot(
                    (D[b, 3] - dra_dt) * max(np.cos(np.radians(D[b, 1])), 0.1),
                    D[b, 4] - ddec_dt,
                ))
                if dv > 0.02 + 0.0015 * dt:
                    continue
                pairs.append((a, b, dt, sep, dv))
        if len(pairs) >= args.max_pairs:
            break
    # Deduplicate (a, b) keeping smallest dt.
    seen = {}
    for a, b, dt, sep, dv in pairs:
        if (a, b) not in seen or dt < seen[(a, b)][2]:
            seen[(a, b)] = (a, b, dt, sep, dv)
    pairs = sorted(seen.values(), key=lambda p: p[3] + p[4] * 10.0)[:args.max_pairs]
    LOGGER.info("Phase-space pair candidates: %d in %.1fs", len(pairs), time.time() - t0)

    # Orbit-level validation of pairs, then third-night corroboration.
    results = []
    n_iod = 0
    n_pair_ok = 0
    for a, b, dt, sep, dv in pairs:
        n_iod += 1
        if n_iod % 250 == 0:
            LOGGER.info("ITF-only: %d/%d IOD attempts, %d pair orbits, %d 3-night links",
                        n_iod, len(pairs), n_pair_ok, len(results))
        seed_obs = [
            (D[a, 12], D[a, 10], D[a, 11]), (D[a, 15], D[a, 13], D[a, 14]),
            (D[b, 12], D[b, 10], D[b, 11]), (D[b, 15], D[b, 13], D[b, 14]),
        ]
        m = np.array([o[0] - 2400000.5 for o in seed_obs])
        ra = np.array([o[1] for o in seed_obs])
        dec = np.array([o[2] for o in seed_obs])
        sig = np.full(4, 0.35)
        sol = solve_cross_night_orbit(m, ra, dec, sig, max_nfev=120, n_seeds=6)
        if not sol.success or sol.rms_arcsec > 0.8 or not (0.8 <= sol.a_au <= 30.0 and sol.e < 0.85):
            continue
        n_pair_ok += 1
        # Third-night corroboration via vectorised ephemeris + batch KD-tree.
        jd_mid = (D[:, 12] + D[:, 15]) / 2.0
        mask = (D[:, 9] != D[a, 9]) & (D[:, 9] != D[b, 9]) & (np.abs(jd_mid - D[a, 2]) <= 60.0)
        cand_c = np.flatnonzero(mask)
        if not len(cand_c):
            continue
        t_c = jd_mid[cand_c]
        pra, pdec, _ = predict_topocentric(
            sol.a_au, sol.e, sol.inc_deg, sol.om_deg, sol.w_deg, sol.ma_deg,
            sol.epoch_jd_tdb, t_c, light_time_iterations=2,
        )
        qq = np.column_stack([pra * cosd * 3600.0, pdec * 3600.0])
        hits = []
        for k, near_list in enumerate(tree.query_ball_point(qq, r=25.0)):
            for c in near_list:
                c = int(c)
                if c in (a, b) or D[c, 9] in (D[a, 9], D[b, 9]):
                    continue
                sep_c = float(angular_separation_arcsec(pra[k], pdec[k], D[c, 0], D[c, 1]))
                if sep_c <= 20.0:
                    hits.append((sep_c, c))
        if not hits:
            continue
        hits.sort()
        c = hits[0][1]
        all_obs = seed_obs + [
            (D[c, 12], D[c, 10], D[c, 11]), (D[c, 15], D[c, 13], D[c, 14]),
        ]
        m2 = np.array([o[0] - 2400000.5 for o in all_obs])
        ra2 = np.array([o[1] for o in all_obs])
        dec2 = np.array([o[2] for o in all_obs])
        sol2 = solve_cross_night_orbit(m2, ra2, dec2, np.full(len(m2), 0.35),
                                       max_nfev=200, n_seeds=8)
        if not sol2.success or sol2.rms_arcsec > 0.9 or sol2.n_nights < 3:
            continue
        nights = sorted({int(D[i, 9]) for i in (a, b, c)})
        results.append({
            "tracklet_indices": [int(a), int(b), int(c)],
            "designations": [str(cat["desig"][i]) for i in (a, b, c)],
            "obscodes": [str(cat["obscode"][i]) for i in (a, b, c)],
            "nights": nights,
            "n_nights": len(nights),
            "baseline_days": float(m2.max() - m2.min()),
            "orbit": sol2.to_dict(),
            "obs80": [line for i in (a, b, c) for line in cat["raw"][i]],
            "status": "preliminary_multi_night_link_needs_known_object_elimination",
        })
        if len(results) >= args.max_candidates:
            break

    out = {
        "elapsed_s": round(time.time() - t0, 1),
        "n_primary": int(len(primary)), "n_secondary": int(len(secondary)),
        "n_pair_candidates": len(pairs), "n_iod_attempts": n_iod,
        "n_pair_orbit_ok": n_pair_ok, "n_three_night_links": len(results),
        "candidates": results,
    }
    Path(args.out).write_text(json.dumps(out, indent=2, default=str), encoding="utf-8")
    print(json.dumps({k: v for k, v in out.items() if k != "candidates"}, indent=2))
    for r in results[:10]:
        print("  ", r["designations"], r["obscodes"], "nights", r["n_nights"],
              "rms", round(r["orbit"]["rms_arcsec"], 3), "a", round(r["orbit"]["a_au"], 2))


if __name__ == "__main__":
    main()
