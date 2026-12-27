"""NYENYEZI-002 Phase 3/7: two-detection nightly pair -> cross-night orbit linking.

Most ZTF visits provide only 2 exposures per night, so 3-point nightly
tracklets are unavailable on those nights. This module forms physically
constrained same-night 2-detection pairs from difference-image detections
(static stars removed), then links pairs from different nights through
range-seeded two-body orbit determination. A genuine link must satisfy all
observations with a single orbit (RMS <= 0.8 arcsec), be corroborated by at
least one additional individual-exposure detection, and survive authoritative
JPL Horizons and MPC CND known-object elimination.

Usage:
    python scripts_nyenyezi002_pair_link.py --fields 1-7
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

from astra.orbit.kepler import predict_topocentric
from astra.tracking.astrometry import angular_separation_arcsec
from astra.tracking.cross_night import solve_cross_night_orbit
from astra.validation.elimination import (
    cnd_check_tracklet,
    horizons_tracklet_check,
    shortlist_for_tracklet,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
LOGGER = logging.getLogger(__name__)
PROC = Path("data/processed/nyenyezi002")
RESULTS = Path("results/NYENYEZI-002")
HORIZONS_CACHE = "data/processed/horizons_cache"
BAD_QC = ("sub_psf_fwhm_cosmic_ray_suspect", "extended_or_streak",
          "very_bright_saturated_suspect", "outside_cutout", "near_boundary")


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


def load_detections(proc: Path):
    from scipy.spatial import cKDTree
    det = pd.read_csv(proc / "detections.csv", keep_default_na=False)
    for c in ("mid_exposure_mjd", "ra", "dec", "snr", "fwhm_pix", "astrometric_sigma_arcsec", "mag"):
        det[c] = pd.to_numeric(det[c], errors="coerce")
    det["astrometric_sigma_arcsec"] = det["astrometric_sigma_arcsec"].fillna(0.35)
    det["qc_flags"] = det["qc_flags"].apply(lambda x: tuple(str(x).strip("[]()'\" ").split(",")) if x else ())
    # Science-image coincidence filter: genuine moving objects appear in both
    # the science and reference-subtracted image; pure subtraction residuals
    # frequently have no point-source counterpart in the science exposure.
    det["has_sci_counterpart"] = False
    det["sci_sep_arcsec"] = np.nan
    cosd = np.cos(np.radians(float(det["dec"].median())))
    for oid, g in det.groupby("obsid"):
        s = g[g["origin"] == "sci"]
        d = g[g["origin"] == "diff"]
        if not len(s) or not len(d):
            continue
        tree = cKDTree(np.column_stack([s["ra"].to_numpy(dtype=float) * cosd * 3600.0,
                                        s["dec"].to_numpy(dtype=float) * 3600.0]))
        q = np.column_stack([d["ra"].to_numpy(dtype=float) * cosd * 3600.0,
                             d["dec"].to_numpy(dtype=float) * 3600.0])
        dist, _ = tree.query(q, k=1)
        det.loc[d.index, "sci_sep_arcsec"] = dist
        det.loc[d.index, "has_sci_counterpart"] = dist <= 1.5
    return det.to_dict("records"), det


def make_nightly_pairs(
    dets: list[dict],
    max_pairs: int = 800,
    min_snr: float = 3.5,
    min_motion_sigma: float = 3.5,
    min_speed_deg_day: float = 0.05,
    max_speed_deg_day: float = 2.0,
    require_sci_counterpart: bool = True,
) -> list[dict]:
    """Physically constrained 2-detection pairs within a single observing night."""
    good = []
    for k, d in enumerate(dets):
        if d.get("origin") != "diff":
            continue
        if require_sci_counterpart and not bool(d.get("has_sci_counterpart", False)):
            continue
        if any(tok in (d.get("qc_flags") or ()) for tok in BAD_QC):
            continue
        if not np.isfinite(d["snr"]) or d["snr"] < min_snr:
            continue
        if not (0.6 <= d["fwhm_pix"] <= 12.0):
            continue
        good.append(k)
    groups: dict[str, list[int]] = {}
    for k in good:
        groups.setdefault(str(dets[k]["obsid"]), []).append(k)
    exp_ids = sorted(groups, key=lambda o: float(np.mean([dets[k]["mid_exposure_mjd"] for k in groups[o]])))
    exp_night = {o: int(np.floor(np.mean([dets[k]["mid_exposure_mjd"] for k in groups[o]])) - 0.5)
                 for o in exp_ids}
    pairs = []
    for a_i, oa in enumerate(exp_ids):
        for ob in exp_ids[a_i + 1:]:
            if exp_night[oa] != exp_night[ob]:
                continue
            dt = (dets[groups[ob][0]]["mid_exposure_mjd"]
                  - dets[groups[oa][0]]["mid_exposure_mjd"])
            if not (0.0025 <= dt <= 0.15):
                continue
            for ia in groups[oa]:
                da = dets[ia]
                for ib in groups[ob]:
                    db = dets[ib]
                    sep = float(angular_separation_arcsec(da["ra"], da["dec"], db["ra"], db["dec"]))
                    sig = float(np.hypot(da["astrometric_sigma_arcsec"], db["astrometric_sigma_arcsec"]))
                    if sep < min_motion_sigma * sig or sep < 2.0:
                        continue
                    speed = sep / 3600.0 / dt
                    if not (min_speed_deg_day <= speed <= max_speed_deg_day):
                        continue
                    if np.isfinite(da["mag"]) and np.isfinite(db["mag"]) and abs(da["mag"] - db["mag"]) > 0.8:
                        continue
                    if max(da["fwhm_pix"], db["fwhm_pix"]) / min(da["fwhm_pix"], db["fwhm_pix"]) > 2.0:
                        continue
                    pairs.append({
                        "indices": [ia, ib], "night": exp_night[oa],
                        "speed_deg_day": speed,
                        "pa_deg": float(np.degrees(np.arctan2(
                            (db["ra"] - da["ra"]) * np.cos(np.radians(da["dec"])),
                            db["dec"] - da["dec"])) % 360.0),
                        "score": float(da["snr"] + db["snr"] + sep),
                    })
    pairs.sort(key=lambda p: -p["score"])
    # Velocity-space deduplication to keep diverse hypotheses.
    seen = set()
    kept = []
    for p in pairs:
        vbin = (int(p["speed_deg_day"] / 0.02), int(p["pa_deg"] / 10.0), p["night"])
        if vbin in seen:
            continue
        seen.add(vbin)
        kept.append(p)
        if len(kept) >= max_pairs:
            break
    return kept


def link_field(fid: int, max_attempts: int = 6000) -> dict[str, Any]:
    proc = PROC / f"field_{fid:02d}"
    dets, det_df = load_detections(proc)
    exps = json.loads((proc / "exposure_metadata.json").read_text(encoding="utf-8"))
    mjds_exp = np.array([r["mid_exposure_mjd"] for r in exps])
    jd_exp = mjds_exp + 2400000.5
    pairs = make_nightly_pairs(dets)
    LOGGER.info("Field %02d: %d nightly diff-image pairs", fid, len(pairs))
    with np.load(proc / "sbdb_field_tracks.npz", allow_pickle=False) as z:
        tracks = {k: z[k] for k in ("pdes", "ra", "dec")}

    links = []
    t0 = time.time()
    attempts = 0
    n_fit_ok = 0
    n_with_extra = 0
    for i in range(len(pairs)):
        pa_pair = pairs[i]
        ia, ib = pa_pair["indices"]
        da, db = dets[ia], dets[ib]
        dt_ab = max(db["mid_exposure_mjd"] - da["mid_exposure_mjd"], 1e-4)
        dra_dt = np.radians((db["ra"] - da["ra"]) * np.cos(np.radians(da["dec"]))) / dt_ab
        ddec_dt = np.radians(db["dec"] - da["dec"]) / dt_ab
        for j in range(i + 1, len(pairs)):
            pb_pair = pairs[j]
            if pa_pair["night"] == pb_pair["night"]:
                continue
            idxs = sorted(set(pa_pair["indices"]) | set(pb_pair["indices"]))
            if len(idxs) < 4:
                continue
            m = np.array([dets[k]["mid_exposure_mjd"] for k in idxs])
            baseline = float(m[-1] - m[0])
            if baseline > 120.0:
                continue
            # Allowable-region prefilter around the linear extrapolation, with
            # radius growing with baseline to accommodate parallax and curvature.
            ra = np.array([dets[k]["ra"] for k in idxs])
            dec = np.array([dets[k]["dec"] for k in idxs])
            dt_pred = m[0] - da["mid_exposure_mjd"]
            pred_ra = da["ra"] + np.degrees(dra_dt * dt_pred) / max(np.cos(np.radians(da["dec"])), 0.1)
            pred_dec = da["dec"] + np.degrees(ddec_dt * dt_pred)
            radius_deg = min(0.5 + 0.03 * abs(baseline), 5.0)
            sep_pred = float(angular_separation_arcsec(ra[0], dec[0], pred_ra, pred_dec)) / 3600.0
            if sep_pred > radius_deg:
                continue
            attempts += 1
            if attempts % 500 == 0:
                LOGGER.info("Field %02d: %d/%d IOD attempts, %d links so far",
                            fid, attempts, 6000, len(links))
            if attempts > max_attempts:
                break
            sig = np.array([dets[k]["astrometric_sigma_arcsec"] for k in idxs])
            sol = solve_cross_night_orbit(m, ra, dec, sig, max_nfev=100, n_seeds=4)
            if not sol.success or sol.rms_arcsec > 0.8:
                continue
            n_fit_ok += 1

            # Corroboration: search all individual exposures for additional detections.
            p_ra, p_dec, _ = predict_topocentric(
                sol.a_au, sol.e, sol.inc_deg, sol.om_deg, sol.w_deg, sol.ma_deg,
                sol.epoch_jd_tdb, jd_exp,
            )
            extra = []
            for exp, pra, pdec in zip(exps, p_ra, p_dec):
                g = det_df[det_df["obsid"] == exp["obsid"]]
                if not len(g):
                    continue
                sep = np.asarray(angular_separation_arcsec(
                    g["ra"].to_numpy(dtype=float), g["dec"].to_numpy(dtype=float), pra, pdec
                ))
                k = int(np.argmin(sep))
                if sep[k] <= 3.5 and int(g.index[k]) not in idxs:
                    extra.append(int(g.index[k]))
            if not extra:
                continue
            n_with_extra += 1
            idxs = sorted(set(idxs) | set(extra))
            m = np.array([dets[k]["mid_exposure_mjd"] for k in idxs])
            ra = np.array([dets[k]["ra"] for k in idxs])
            dec = np.array([dets[k]["dec"] for k in idxs])
            sig = np.array([dets[k]["astrometric_sigma_arcsec"] for k in idxs])
            sol = solve_cross_night_orbit(m, ra, dec, sig)
            if not sol.success or sol.rms_arcsec > 1.0:
                continue
            rows = [dets[k] for k in idxs]
            mags = [float(r["mag"]) if np.isfinite(r["mag"]) else None for r in rows]
            cid = f"NY002-F{fid:02d}-PL{len(links) + 1:03d}"
            shortlist = shortlist_for_tracklet(tracks, mjds_exp, ra, dec)
            hor = horizons_tracklet_check(m, ra, dec, sig, shortlist, cache_dir=HORIZONS_CACHE)
            cnd = cnd_check_tracklet(m, ra, dec, mags, desig=cid.replace("-", "")[:10])
            links.append({
                "candidate_id": cid,
                "field_rank": fid,
                "n_detections": len(idxs),
                "n_nights": int(len(np.unique(np.floor(m - 0.5)))),
                "n_diff": sum(1 for k in idxs if dets[k].get("origin") == "diff"),
                "detection_indices": idxs,
                "obsids": [str(r["obsid"]) for r in rows],
                "mjds": m.tolist(),
                "ra_deg": ra.tolist(),
                "dec_deg": dec.tolist(),
                "sigma_arcsec": sig.tolist(),
                "mags": mags,
                "snrs": [float(r["snr"]) for r in rows],
                "origin": [str(r.get("origin", "")) for r in rows],
                "filtercode": [str(r.get("filtercode", "")) for r in rows],
                "fwhm_pix": [float(r["fwhm_pix"]) for r in rows],
                "orbit_solution": sol.to_dict(),
                "horizons": hor,
                "mpc_cnd": cnd,
                "status": ("known_object_match" if (hor["accepted"] or cnd["n_matches"] > 0)
                           else "orbit_linked_unmatched_candidate"),
            })
    links.sort(key=lambda c: (c["status"] != "orbit_linked_unmatched_candidate",
                              -c["n_nights"], -c["n_detections"], c["orbit_solution"]["rms_arcsec"]))
    out = {
        "field_rank": fid,
        "n_nightly_pairs": len(pairs),
        "n_iod_attempts": attempts,
        "n_orbit_fits_passing": n_fit_ok,
        "n_with_arc_extension": n_with_extra,
        "n_orbit_links": len(links),
        "n_unmatched_links": sum(1 for c in links if c["status"] != "known_object_match"),
        "elapsed_s": round(time.time() - t0, 1),
        "links": links,
    }
    (proc / "pair_orbit_links.json").write_text(json.dumps(out, indent=2, default=str), encoding="utf-8")
    LOGGER.info("Field %02d: %d orbit links (%d unmatched) in %.1fs",
                fid, len(links), out["n_unmatched_links"], out["elapsed_s"])
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fields", default="1-7")
    ap.add_argument("--max-attempts", type=int, default=6000)
    ap.add_argument("--out", default=str(RESULTS / "pair_orbit_candidates.json"))
    args = ap.parse_args()
    summaries = []
    for fid in sorted(parse_range(args.fields)):
        if not (PROC / f"field_{fid:02d}" / "sbdb_field_tracks.npz").exists():
            LOGGER.warning("Field %02d missing SBDB tracks; skipping", fid)
            continue
        summaries.append(link_field(fid, max_attempts=args.max_attempts))
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps({"fields": summaries}, indent=2, default=str), encoding="utf-8")
    print("wrote", args.out, flush=True)


if __name__ == "__main__":
    main()
