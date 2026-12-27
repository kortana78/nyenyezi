"""NYENYEZI-002 Phases 3-5: associate, eliminate known objects, rank candidates.

Usage:
    python scripts_nyenyezi002_analyze_fields.py --fields 1-5
"""

from __future__ import annotations

import argparse
import json
import logging
import time
from pathlib import Path

import numpy as np
import pandas as pd

from astra.ranking.candidate_rank import (
    RankedCandidate,
    RankingConfig,
    apply_quality_gates,
    compute_rank,
    morphology_check,
)
from astra.tracking.association_v2 import AssociationConfig, associate_tracklets_v2
from astra.validation.crossmatch import load_sbdb_elements
from astra.validation.elimination import (
    build_field_sbdb_tracks,
    cnd_check_tracklet,
    horizons_tracklet_check,
    shortlist_for_tracklet,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
LOGGER = logging.getLogger(__name__)

SBDB_H20 = "data/raw/sbdb_mba_H20.json"
HORIZONS_CACHE = "data/processed/horizons_cache"
PROC_ROOT = Path("data/processed/nyenyezi002")
RESULTS = Path("results/NYENYEZI-002")


def parse_field_range(spec: str) -> set[int]:
    out: set[int] = set()
    for part in spec.split(","):
        part = part.strip()
        if "-" in part:
            a, b = part.split("-")
            out.update(range(int(a), int(b) + 1))
        elif part:
            out.add(int(part))
    return out


def analyze_field(fid: int, elements: pd.DataFrame, assoc_cfg: AssociationConfig,
                  rank_cfg: RankingConfig) -> dict:
    proc = PROC_ROOT / f"field_{fid:02d}"
    det = pd.read_csv(proc / "detections.csv", keep_default_na=False)
    det["mag"] = pd.to_numeric(det["mag"], errors="coerce")
    det["astrometric_sigma_arcsec"] = pd.to_numeric(det["astrometric_sigma_arcsec"], errors="coerce")
    det["snr"] = pd.to_numeric(det["snr"], errors="coerce")
    for col in ("qc_flags",):
        det[col] = det[col].apply(lambda x: tuple(str(x).strip("[]()'\" ").split(",")) if x else ())
    dets = det.to_dict("records")
    diff_dets = [d for d in dets if d.get("origin") == "diff"]
    with (proc / "exposure_metadata.json").open("r", encoding="utf-8") as fh:
        exps = json.load(fh)
    mjds_exp = np.array([r["mid_exposure_mjd"] for r in exps])
    ra_c = float(np.median([r["crval1"] for r in exps]))
    dec_c = float(np.median([r["crval2"] for r in exps]))

    t0 = time.time()
    trks_diff = associate_tracklets_v2(diff_dets, cfg=assoc_cfg)
    t_diff = time.time() - t0
    t0 = time.time()
    trks_all = associate_tracklets_v2(dets, cfg=assoc_cfg)
    t_all = time.time() - t0
    # Merge by detection-index sets, preferring difference-image-rich solutions.
    by_key = {}
    for trk in trks_all + trks_diff:
        key = tuple(trk.detection_indices)
        n_diff = sum(1 for k in trk.detection_indices if dets[k].get("origin") == "diff")
        prev = by_key.get(key)
        if prev is None or n_diff > prev[0]:
            by_key[key] = (n_diff, trk)
    tracklets = [t for _, t in sorted(by_key.values(), key=lambda x: -x[1].score)]
    LOGGER.info("Field %02d: %d diff-only (%.1fs) + %d all-det (%.1fs) -> %d unique tracklets",
                fid, len(trks_diff), t_diff, len(trks_all), t_all, len(tracklets))

    # SBDB H<=20 two-body track cache for authoritative elimination.
    t0 = time.time()
    tracks = build_field_sbdb_tracks(
        elements, mjds_exp, ra_c, dec_c, radius_deg=5.0,
        cache_path=proc / "sbdb_field_tracks.npz",
    )
    t_sbdb = time.time() - t0
    LOGGER.info("Field %02d: SBDB prefilter %.1fs, %d objects in 5 deg cone",
                fid, t_sbdb, len(tracks["pdes"]))

    elimination_rows = []
    ranked: list[RankedCandidate] = []
    all_designations: set[str] = set()
    for idx, trk in enumerate(tracklets):
        mjds = np.asarray(trk.mjds)
        ra = np.asarray(trk.ra_deg)
        dec = np.asarray(trk.dec_deg)
        sigma = np.asarray(trk.sigma_arcsec)
        shortlist = shortlist_for_tracklet(tracks, mjds_exp, ra, dec)
        all_designations.update(shortlist)
        hor = horizons_tracklet_check(mjds, ra, dec, sigma, shortlist, cache_dir=HORIZONS_CACHE)
        cnd = cnd_check_tracklet(mjds, ra, dec, trk.mags, desig=f"AS{idx + 1:04d}X")
        n_diff = sum(1 for k in trk.detection_indices if dets[k].get("origin") == "diff")
        morph_ok = morphology_check(trk, dets)
        horizons_min = min((min(x["per_epoch_sep_arcsec"]) for x in [hor["best"]] if x), default=np.inf)
        # Orbital plausibility check via the existing preliminary least-squares fitter.
        orbit_summary: dict = {"attempted": False, "plausible": False}
        orbit_ok = False
        if len(mjds) >= 4 and trk.n_nights >= 2:
            orbit_summary["attempted"] = True
            try:
                from astra.orbit.fit_orbit import fit_preliminary_orbit
                ofit = fit_preliminary_orbit(mjds, ra, dec, sigma, max_nfev=150)
                orbit_summary.update({
                    "a_au": ofit.a, "e": ofit.e, "inc_deg": ofit.inc_deg,
                    "rms_arcsec": ofit.rms_arcsec, "success": ofit.success,
                    "condition_number": ofit.condition_number,
                })
                orbit_ok = bool(ofit.success and 0.8 <= ofit.a <= 50.0
                                and ofit.e < 0.95 and ofit.rms_arcsec <= 2.0
                                and np.isfinite(ofit.rms_arcsec))
                orbit_summary["plausible"] = orbit_ok
            except Exception as exc:
                orbit_summary["error"] = str(exc)
        fails = apply_quality_gates(
            trk, rank_cfg, n_diff, cnd["n_matches"],
            hor["best"]["max_sep_arcsec"] if hor["best"] else np.inf,
            hor["best"]["reduced_chi2"] if hor["best"] else np.inf,
        )
        score, comp = compute_rank(trk, rank_cfg, n_diff, horizons_min, orbit_ok, morph_ok)
        cid = f"NY002-F{fid:02d}-{idx + 1:04d}"
        trk.crossmatch = {"horizons": hor, "mpc_cnd": cnd}
        trk.status = "known_object_match" if (hor["accepted"] or cnd["n_matches"] > 0) else (
            "candidate" if not fails else "rejected_quality_gate"
        )
        rc = RankedCandidate(
            candidate_id=cid, tracklet=trk, gates_passed=(len(fails) == 0),
            failed_gates=fails, score=score if not fails else 0.0,
            components=comp, orbit_summary=orbit_summary,
        )
        ranked.append(rc)
        elimination_rows.append({
            "candidate_id": cid, "status": trk.status, "n_detections": len(mjds),
            "n_exposures": len(set(trk.obsids)), "n_nights": trk.n_nights,
            "n_diff": n_diff, "horizons_queried": hor["n_queried"],
            "horizons_accepted": hor["accepted"],
            "horizons_best_designation": hor["best"]["designation"] if hor["best"] else None,
            "horizons_best_mean_sep": hor["best"]["mean_sep_arcsec"] if hor["best"] else None,
            "horizons_best_reduced_chi2": hor["best"]["reduced_chi2"] if hor["best"] else None,
            "cnd_matches": cnd["n_matches"], "cnd_designations": cnd["designations"],
            "failed_gates": fails, "rank_score": rc.score,
        })

    out = {
        "field_rank": fid,
        "ra_deg": ra_c, "dec_deg": dec_c,
        "n_exposures": len(exps),
        "n_detections": len(dets), "n_diff_detections": len(diff_dets),
        "n_tracklets_diff_only": len(trks_diff), "n_tracklets_all": len(trks_all),
        "n_unique_tracklets": len(tracklets),
        "n_sbdb_field_tracks": len(tracks["pdes"]),
        "n_unique_horizons_designations_queried": len(all_designations),
        "timing_s": {"assoc_diff": round(t_diff, 1), "assoc_all": round(t_all, 1),
                     "sbdb": round(t_sbdb, 1)},
        "config_assoc": assoc_cfg.to_dict(), "config_rank": rank_cfg.to_dict(),
        "tracklets": [t.to_dict() for t in tracklets],
        "candidates": [r.to_dict() for r in ranked],
        "elimination": elimination_rows,
    }
    with (proc / "analysis.json").open("w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, default=str)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fields", default="1-5")
    ap.add_argument("--out", default=str(RESULTS / "campaign_analysis.json"))
    args = ap.parse_args()
    elements = load_sbdb_elements(SBDB_H20)
    assoc_cfg = AssociationConfig()
    rank_cfg = RankingConfig()
    summaries = []
    for fid in sorted(parse_field_range(args.fields)):
        t0 = time.time()
        res = analyze_field(fid, elements, assoc_cfg, rank_cfg)
        res["total_field_time_s"] = round(time.time() - t0, 1)
        summaries.append(res)
        passing = [c for c in res["candidates"] if c["gates_passed"]]
        known = sum(1 for e in res["elimination"] if e["status"] == "known_object_match")
        print(f"Field {fid:02d}: {res['n_unique_tracklets']} tracklets, "
              f"{known} known-object matches, {len(passing)} gate-passing candidates, "
              f"{res['total_field_time_s']}s", flush=True)
    with Path(args.out).open("w", encoding="utf-8") as fh:
        json.dump({"fields": summaries}, fh, indent=2, default=str)
    print(f"Wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
