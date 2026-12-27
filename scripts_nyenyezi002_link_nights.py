"""NYENYEZI-002 Phase 3/7: cross-night orbit linking and arc extension.

Takes single-night tracklets produced by the V2 association stage, links pairs
across nights using range-seeded two-body orbit determination
(:mod:`astra.tracking.cross_night`), searches all individual exposures of the
same field for additional detections consistent with the preliminary orbit,
and records authoritative Horizons + MPC CND elimination evidence for every
multi-night solution.

Usage:
    python scripts_nyenyezi002_link_nights.py --fields 1-4
"""

from __future__ import annotations

import argparse
import json
import logging
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from astra.tracking.astrometry import angular_separation_arcsec
from astra.tracking.cross_night import solve_cross_night_orbit
from astra.validation.cross_survey import check_candidate_cross_survey
from astra.validation.elimination import cnd_check_tracklet, horizons_tracklet_check, shortlist_for_tracklet

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
LOGGER = logging.getLogger(__name__)
PROC = Path("data/processed/nyenyezi002")
RESULTS = Path("results/NYENYEZI-002")
HORIZONS_CACHE = "data/processed/horizons_cache"
SBDB_TRACKS = "data/processed/nyenyezi002/field_{fid:02d}/sbdb_field_tracks.npz"


def parse_range(spec: str) -> set[int]:
    out = set()
    for part in spec.split(","):
        part = part.strip()
        if "-" in part:
            a, b = part.split("-")
            out.update(range(int(a), int(b) + 1))
        elif part:
            out.add(int(part))
    return out


def _pa_diff(a: float, b: float) -> float:
    return abs((a - b + 180.0) % 360.0 - 180.0)


def _candidate_from_detections(
    dets: list[dict], idxs: list[int], fid: int, label: str
) -> dict[str, Any]:
    rows = [dets[k] for k in idxs]
    return {
        "candidate_id": f"NY002-F{fid:02d}-{label}",
        "field_rank": fid,
        "obsids": [str(r["obsid"]) for r in rows],
        "mid_exposure_mjd": [float(r["mid_exposure_mjd"]) for r in rows],
        "mjds": [float(r["mid_exposure_mjd"]) for r in rows],
        "ra_deg": [float(r["ra"]) for r in rows],
        "dec_deg": [float(r["dec"]) for r in rows],
        "sigma_arcsec": [float(r["astrometric_sigma_arcsec"]) for r in rows],
        "mags": [float(r["mag"]) if str(r.get("mag", "")).strip() else None for r in rows],
        "mag_errs": [float(r["mag_err"]) if str(r.get("mag_err", "")).strip() else None for r in rows],
        "snrs": [float(r["snr"]) for r in rows],
        "fwhm_pix": [float(r["fwhm_pix"]) for r in rows],
        "filtercode": [str(r.get("filtercode", "")) for r in rows],
        "origin": [str(r.get("origin", "")) for r in rows],
        "detection_indices": idxs,
        "qc_flags": [r.get("qc_flags", ()) for r in rows],
    }


def link_field(fid: int) -> dict[str, Any]:
    proc = PROC / f"field_{fid:02d}"
    analysis = json.loads((proc / "analysis.json").read_text(encoding="utf-8"))
    det = pd.read_csv(proc / "detections.csv", keep_default_na=False)
    det["mag"] = pd.to_numeric(det["mag"], errors="coerce")
    det["astrometric_sigma_arcsec"] = pd.to_numeric(det["astrometric_sigma_arcsec"], errors="coerce")
    det["snr"] = pd.to_numeric(det["snr"], errors="coerce")
    det["fwhm_pix"] = pd.to_numeric(det["fwhm_pix"], errors="coerce")
    det["qc_flags"] = det["qc_flags"].apply(lambda x: tuple(str(x).strip("[]()'\" ").split(",")) if x else ())
    dets = det.to_dict("records")
    exps = json.loads((proc / "exposure_metadata.json").read_text(encoding="utf-8"))
    mjds_exp = np.array([r["mid_exposure_mjd"] for r in exps])

    nightly = [
        t for t in analysis["tracklets"]
        if t["n_nights"] == 1
        and len(t["detection_indices"]) >= 3
        and t["fit"]["reduced_chi2"] <= 3.0
        and t["fit"]["residual_rms_arcsec"] <= 1.8
        and t["fit"]["delta_chi2_static"] >= 25.0
        and 0.06 <= t["fit"]["speed_arcsec_per_hour"] * 24.0 / 3600.0 <= 1.5
    ]
    LOGGER.info("Field %02d: %d clean single-night tracklets", fid, len(nightly))
    links = []
    t0 = time.time()
    for i in range(len(nightly)):
        a = nightly[i]
        for j in range(i + 1, len(nightly)):
            b = nightly[j]
            if abs(np.median(a["mjds"]) - np.median(b["mjds"])) < 0.5:
                continue
            # Velocity compatibility prefilter (allows modest curvature/parallax).
            va, vb = a["fit"]["speed_arcsec_per_hour"], b["fit"]["speed_arcsec_per_hour"]
            if not (0.4 <= va / max(vb, 1e-6) <= 2.5):
                continue
            if _pa_diff(a["fit"]["position_angle_deg"], b["fit"]["position_angle_deg"]) > 35.0:
                continue
            idxs = sorted(set(a["detection_indices"]) | set(b["detection_indices"]))
            if len(set(dets[k]["obsid"] for k in idxs)) < 4:
                continue
            mjds = np.array([dets[k]["mid_exposure_mjd"] for k in idxs])
            ra = np.array([dets[k]["ra"] for k in idxs])
            dec = np.array([dets[k]["dec"] for k in idxs])
            sigma = np.array([dets[k]["astrometric_sigma_arcsec"] for k in idxs])
            sol = solve_cross_night_orbit(mjds, ra, dec, sigma)
            if not sol.success:
                continue

            # Extend the arc: predict positions on all field exposures and find
            # any additional individual-exposure detections within 4 arcsec.
            from astra.orbit.kepler import predict_topocentric
            jd_exp = mjds_exp + 2400000.5
            p_ra, p_dec, _ = predict_topocentric(
                sol.a_au, sol.e, sol.inc_deg, sol.om_deg, sol.w_deg, sol.ma_deg,
                sol.epoch_jd_tdb, jd_exp,
            )
            extra = []
            for exp, pra, pdec in zip(exps, p_ra, p_dec):
                g = det[det["obsid"] == exp["obsid"]]
                if not len(g):
                    continue
                sep = np.asarray(angular_separation_arcsec(
                    g["ra"].to_numpy(), g["dec"].to_numpy(), pra, pdec
                ))
                k = int(np.argmin(sep))
                if sep[k] <= 4.0 and int(g.index[k]) not in idxs:
                    extra.append(int(g.index[k]))
            if extra:
                idxs = sorted(set(idxs) | set(extra))
                mjds = np.array([dets[k]["mid_exposure_mjd"] for k in idxs])
                ra = np.array([dets[k]["ra"] for k in idxs])
                dec = np.array([dets[k]["dec"] for k in idxs])
                sigma = np.array([dets[k]["astrometric_sigma_arcsec"] for k in idxs])
                sol = solve_cross_night_orbit(mjds, ra, dec, sigma)
                if not sol.success:
                    continue

            cand = _candidate_from_detections(dets, idxs, fid, f"XL{len(links) + 1:03d}")
            cand["n_nights"] = int(len(np.unique(np.floor(mjds - 0.5))))
            cand["n_exposures"] = int(len(set(cand["obsids"])))
            cand["n_diff"] = sum(1 for k in idxs if dets[k].get("origin") == "diff")
            cand["orbit_solution"] = sol.to_dict()
            cand["arc_extension_detections"] = extra

            # Authoritative known-object elimination on the multi-night arc.
            with np.load(SBDB_TRACKS.format(fid=fid), allow_pickle=False) as z:
                tracks = {k: z[k] for k in ("pdes", "ra", "dec")}
            shortlist = shortlist_for_tracklet(tracks, mjds_exp, ra, dec)
            hor = horizons_tracklet_check(mjds, ra, dec, sigma, shortlist,
                                          cache_dir=HORIZONS_CACHE)
            cnd = cnd_check_tracklet(mjds, ra, dec, cand["mags"],
                                     desig=cand["candidate_id"].replace("-", "")[:10])
            cand["known_object_elimination"] = {"horizons": hor, "mpc_cnd": cnd}
            cand["status"] = (
                "known_object_match" if (hor["accepted"] or cnd["n_matches"] > 0)
                else "cross_night_unmatched_candidate"
            )
            links.append(cand)

    links.sort(key=lambda c: (c["status"] != "cross_night_unmatched_candidate",
                              -c["n_nights"], -len(c["detection_indices"]),
                              c["orbit_solution"]["rms_arcsec"]))
    out = {
        "field_rank": fid,
        "n_nightly_tracklets": len(nightly),
        "n_cross_night_links": len(links),
        "n_unmatched_links": sum(1 for c in links if c["status"] != "known_object_match"),
        "elapsed_s": round(time.time() - t0, 1),
        "links": links,
    }
    (proc / "cross_night_links.json").write_text(json.dumps(out, indent=2, default=str), encoding="utf-8")
    LOGGER.info("Field %02d: %d cross-night links (%d unmatched) in %.1fs",
                fid, len(links), out["n_unmatched_links"], out["elapsed_s"])
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fields", default="1-4")
    ap.add_argument("--out", default=str(RESULTS / "cross_night_candidates.json"))
    args = ap.parse_args()
    results = []
    for fid in sorted(parse_range(args.fields)):
        if not (PROC / f"field_{fid:02d}" / "analysis.json").exists():
            LOGGER.warning("Field %02d not analysed yet; skipping", fid)
            continue
        results.append(link_field(fid))
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps({"fields": results}, indent=2, default=str), encoding="utf-8")
    print("wrote", args.out, flush=True)


if __name__ == "__main__":
    main()
