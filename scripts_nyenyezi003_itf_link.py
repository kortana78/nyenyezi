"""NYENYEZI-003 Priority 2 & 4: link MPC ITF isolated tracklets to our ZTF
individual-exposure detections using the orbit-first admissible-region engine.

ITF observations are real, MPC-published isolated tracklets (predominantly
Pan-STARRS F51/F52 and G96 in our field footprints during 2018-2019). Any
consistent multi-night orbit connecting an ITF tracklet to ZTF detections is
a cross-survey candidate requiring authoritative known-object elimination.

Usage:
    python scripts_nyenyezi003_itf_link.py
"""

from __future__ import annotations

import csv
import json
import logging
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

from scripts_nyenyezi003_orbit_first import (
    exposure_index, field_detections, seed_pairs,
)
from astra.orbit.orbit_first_engine import associate_seed_orbit_first
from astra.tracking.astrometry import angular_separation_arcsec

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
LOGGER = logging.getLogger(__name__)
MPC = Path("data/processed/mpc")
PROC = Path("data/processed/nyenyezi002")
OUT = Path("results/NYENYEZI-003")
CAT = Path("results/NYENYEZI-002/search_field_catalogue.json")


def load_itf_near() -> list[dict[str, Any]]:
    rows = []
    with (MPC / "itf_near_fields.csv").open("r", encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            try:
                rows.append({
                    "packed_desig": r["packed_desig"], "obscode": r["obscode"],
                    "jd": float(r["jd"]), "mjd": float(r["jd"]) - 2400000.5,
                    "ra": float(r["ra_deg"]), "dec": float(r["dec_deg"]),
                    "mag": float(r["mag"]) if r["mag"] else np.nan,
                    "obs_type": r["obs_type"], "raw": r["raw"],
                    "field_ranks": [int(x) for x in r["field_ranks"].split(";") if x],
                })
            except (ValueError, TypeError):
                continue
    return rows


def itf_tracklets(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    g: dict[tuple[str, str, int], list[dict[str, Any]]] = defaultdict(list)
    for r in rows:
        night = int(np.floor(r["jd"] - 0.5))
        g[(r["packed_desig"], r["obscode"], night)].append(r)
    out = []
    for (desig, obscode, night), obs in sorted(g.items()):
        obs.sort(key=lambda r: r["jd"])
        if len(obs) < 2:
            continue
        out.append({"desig": desig, "obscode": obscode, "night": night, "obs": obs})
    return out


def main() -> None:
    t_start = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    fields = json.loads(CAT.read_text(encoding="utf-8"))["fields"]
    centers = [(int(f["rank"]), float(f["cutout_ra_deg"]), float(f["cutout_dec_deg"]))
               for f in fields]
    itf_rows = load_itf_near()
    tracks = itf_tracklets(itf_rows)
    LOGGER.info("ITF near-field: %d observations, %d same-night tracklets",
                len(itf_rows), len(tracks))

    all_cands: list[dict[str, Any]] = []
    seed_stats = {"n_tracklets_tried": 0, "n_hyps": 0, "n_prop": 0}
    for fid in range(1, 10):
        ztf_dets, _, _ = field_detections(fid)
        cra, cdec = next((ra, dec) for r, ra, dec in centers if r == fid)
        # ITF observations within 0.55 deg of this field centre.
        local_itf = [r for r in itf_rows if float(angular_separation_arcsec(
            r["ra"], r["dec"], cra, cdec)) <= 0.55 * 3600.0]
        if not local_itf:
            continue
        local_tracks = [
            t for t in tracks if float(angular_separation_arcsec(
                t["obs"][0]["ra"], t["obs"][0]["dec"], cra, cdec)) <= 0.55 * 3600.0
        ]
        # Build combined detection list: ZTF diff+cp and ITF observations.
        combined = [d for d in ztf_dets if d.get("origin") == "diff" and d.get("has_sci_counterpart")]
        n_ztf_kept = len(combined)
        itf_recs = []
        for r in local_itf:
            rec = {
                "obsid": f"itf_{r['obscode']}_{int(np.floor(r['jd'] - 0.5))}_{r['packed_desig'].strip()}",
                "mid_exposure_mjd": r["mjd"], "ra": r["ra"], "dec": r["dec"],
                "astrometric_sigma_arcsec": 0.35, "snr": 10.0, "fwhm_pix": 3.0,
                "mag": r["mag"], "origin": "itf", "qc_flags": (),
                "packed_desig": r["packed_desig"], "obscode": r["obscode"],
                "field_rank": fid, "has_sci_counterpart": True,
            }
            itf_recs.append(rec)
        combined.extend(itf_recs)
        ei = exposure_index(combined)
        exps_sorted = sorted((o for o in ei if o != "__cosd__"), key=lambda o: ei[o]["jd"])
        trees = {o: ei[o]["tree"] for o in exps_sorted}
        # Map (desig, obscode, jd) -> combined index.
        itf_idx = {round(r["mid_exposure_mjd"], 7): n_ztf_kept + k
                   for k, r in enumerate(itf_recs)}
        n_field = 0
        for t in local_tracks:
            i1 = itf_idx.get(round(t["obs"][0]["mjd"], 7))
            i2 = itf_idx.get(round(t["obs"][1]["mjd"], 7))
            if i1 is None or i2 is None:
                continue
            seed_stats["n_tracklets_tried"] += 1
            cands, st = associate_seed_orbit_first({"indices": (i1, i2), "rank": 1},
                                                   combined, ei, exps_sorted, trees,
                                                   max_iod=40)
            seed_stats["n_hyps"] += st["n_hyps"]
            seed_stats["n_prop"] += st["n_prop"]
            n_field += 1
            for c in cands:
                d = c.to_dict()
                d["field_rank"] = fid
                d["itf_designation"] = t["desig"]
                d["itf_obscode"] = t["obscode"]
                d["itf_night"] = t["night"]
                d["n_ztf_detections"] = sum(1 for k in c.detection_indices
                                            if combined[k].get("origin") == "diff")
                d["n_itf_detections"] = sum(1 for k in c.detection_indices
                                            if combined[k].get("origin") == "itf")
                d["obsids"] = [str(combined[k]["obsid"]) for k in c.detection_indices]
                all_cands.append(d)
        LOGGER.info("Field %02d: %d ITF tracklets linked, %d candidates so far",
                    fid, n_field, len(all_cands))
    all_cands.sort(key=lambda c: (c["rms_arcsec"], -c["n_nights"]))
    out = {
        "elapsed_s": round(time.time() - t_start, 1),
        "seed_stats": seed_stats,
        "n_candidates": len(all_cands),
        "candidates": all_cands[:100],
    }
    (OUT / "itf_cross_epoch_links.json").write_text(
        json.dumps(out, indent=2, default=str), encoding="utf-8"
    )
    print(json.dumps({k: v for k, v in out.items() if k != "candidates"}, indent=2))
    for c in all_cands[:10]:
        print("  ", c["itf_designation"], c["itf_obscode"], "nights", c["n_nights"],
              "ztf", c["n_ztf_detections"], "itf", c["n_itf_detections"],
              "rms", round(c["rms_arcsec"], 3), "a", round(c["a_au"], 2))


if __name__ == "__main__":
    main()
