"""NYENYEZI-003 Priority 3 & 4: orbit-first discovery engine and controlled
comparison against the tracklet-first pipeline.

Seeds:
  * ZTF same-night 2-detection pairs (science+diff coincidence, QC-clean);
  * MPC ITF isolated same-night tracklets in our field footprint (real,
    already-published isolated tracklets from Pan-STARRS / other surveys).

For each seed the admissible region (rho, rhodot) is discretised, filtered by
physical solar-system bounds, propagated to every exposure epoch with 2-body
dynamics + light time + topocentric parallax, and associated with
uncertainty-aware gates. Multi-night links are refined by 6-parameter orbit
least squares and given an importance-weighted Bayesian posterior over the
admissible region, a Poisson chance-alignment probability, and known-object
elimination.

Usage:
    python scripts_nyenyezi003_orbit_first.py --validate
    python scripts_nyenyezi003_orbit_first.py --run --fields 1-9
    python scripts_nyenyezi003_orbit_first.py --null --fields 5,9
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from astra.orbit.admissible_region import (
    AdmissibleHypothesis, OrbitFirstCandidate, admissible_region,
    p_chance_alignment, propagate_hypotheses, refine_orbit_state,
)
from astra.orbit.orbit_first_engine import associate_seed_orbit_first
from astra.orbit.kepler import C_AU_PER_DAY, PALOMAR, earth_heliocentric_ecliptic, utc_jd_to_tdb
from astra.tracking.astrometry import angular_separation_arcsec
from astra.tracking.cross_night import state_to_elements

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
LOGGER = logging.getLogger(__name__)
PROC = Path("data/processed/nyenyezi002")
MPC = Path("data/processed/mpc")
OUT = Path("results/NYENYEZI-003")
BAD_QC = ("sub_psf_fwhm_cosmic_ray_suspect", "extended_or_streak",
          "very_bright_saturated_suspect", "outside_cutout", "near_boundary")


def field_detections(fid: int, randomize: bool = False, seed: int = 0) -> tuple[list[dict[str, Any]], pd.DataFrame, dict[str, Any]]:
    """Load per-field detections with science/diff coincidence flags."""
    proc = PROC / f"field_{fid:02d}"
    det = pd.read_csv(proc / "detections.csv", keep_default_na=False)
    for c in ("mid_exposure_mjd", "ra", "dec", "snr", "fwhm_pix",
              "astrometric_sigma_arcsec", "mag"):
        det[c] = pd.to_numeric(det[c], errors="coerce")
    det["astrometric_sigma_arcsec"] = det["astrometric_sigma_arcsec"].fillna(0.35)
    det["qc_flags"] = det["qc_flags"].apply(
        lambda x: tuple(str(x).strip("[]()'\" ").split(",")) if x else ()
    )
    det["has_sci_counterpart"] = False
    det["sci_sep_arcsec"] = np.nan
    cosd = np.cos(np.radians(float(det["dec"].median())))
    for oid, g in det.groupby("obsid"):
        s, d = g[g["origin"] == "sci"], g[g["origin"] == "diff"]
        if not len(s) or not len(d):
            continue
        tree = cKDTree(np.column_stack([s["ra"].to_numpy(float) * cosd * 3600.0,
                                        s["dec"].to_numpy(float) * 3600.0]))
        dist, _ = tree.query(np.column_stack([d["ra"].to_numpy(float) * cosd * 3600.0,
                                              d["dec"].to_numpy(float) * 3600.0]))
        det.loc[d.index, "sci_sep_arcsec"] = dist
        det.loc[d.index, "has_sci_counterpart"] = dist <= 1.5
    meta = {
        "field_rank": fid,
        "n_detections": int(len(det)),
        "n_diff": int((det["origin"] == "diff").sum()),
        "area_arcsec2": 900.0 * 900.0,
    }
    if randomize:
        # Null calibration: preserve exact exposure cadence, density and
        # magnitude/SNR distribution, but destroy real sky correlations.
        rng = np.random.default_rng(seed + fid * 1000)
        ra = det["ra"].to_numpy(float).copy()
        dec = det["dec"].to_numpy(float).copy()
        for oid, g in det.groupby("obsid"):
            idx = g.index.to_numpy()
            center_ra = float(np.mean(ra[idx]))
            center_dec = float(np.mean(dec[idx]))
            half = 450.0 / 3600.0
            ra[idx] = center_ra + rng.uniform(-half / max(np.cos(np.radians(center_dec)), 0.1),
                                               half / max(np.cos(np.radians(center_dec)), 0.1),
                                               size=len(idx))
            dec[idx] = center_dec + rng.uniform(-half, half, size=len(idx))
        det["ra"], det["dec"] = ra, dec
    return det.to_dict("records"), det, meta


def seed_pairs(dets: list[dict[str, Any]], max_seeds: int = 250,
               use_diff: bool = True) -> list[dict[str, Any]]:
    """Deduplicated same-night 2-detection hypotheses (the orbit-first seeds)."""
    good = []
    for k, d in enumerate(dets):
        if use_diff:
            if d.get("origin") != "diff" or not bool(d.get("has_sci_counterpart", False)):
                continue
        else:
            if d.get("origin") != "sci":
                continue
        if any(tok in (d.get("qc_flags") or ()) for tok in BAD_QC):
            continue
        if not np.isfinite(d["snr"]) or d["snr"] < 3.5:
            continue
        if not (0.6 <= d["fwhm_pix"] <= 12.0):
            continue
        good.append(k)
    groups: dict[str, list[int]] = {}
    for k in good:
        groups.setdefault(str(dets[k]["obsid"]), []).append(k)
    exps = sorted(groups, key=lambda o: float(np.mean([dets[k]["mid_exposure_mjd"] for k in groups[o]])))
    night = {o: int(np.floor(np.mean([dets[k]["mid_exposure_mjd"] for k in groups[o]])) - 0.5)
             for o in exps}
    pairs = []
    for a_i, oa in enumerate(exps):
        for ob in exps[a_i + 1:]:
            if night[oa] != night[ob]:
                continue
            dt = float(np.mean([dets[k]["mid_exposure_mjd"] for k in groups[ob]])
                       - np.mean([dets[k]["mid_exposure_mjd"] for k in groups[oa]]))
            if not (0.0025 <= dt <= 0.15):
                continue
            for ia in groups[oa]:
                da = dets[ia]
                for ib in groups[ob]:
                    db = dets[ib]
                    sep = float(angular_separation_arcsec(da["ra"], da["dec"], db["ra"], db["dec"]))
                    sig = float(np.hypot(da["astrometric_sigma_arcsec"], db["astrometric_sigma_arcsec"]))
                    if sep < max(2.0, 3.5 * sig):
                        continue
                    speed = sep / 3600.0 / dt
                    if not (0.04 <= speed <= 2.0):
                        continue
                    if np.isfinite(da["mag"]) and np.isfinite(db["mag"]) and abs(da["mag"] - db["mag"]) > 0.8:
                        continue
                    if max(da["fwhm_pix"], db["fwhm_pix"]) / min(da["fwhm_pix"], db["fwhm_pix"]) > 2.0:
                        continue
                    pa = float(np.degrees(np.arctan2(
                        (db["ra"] - da["ra"]) * np.cos(np.radians(da["dec"])),
                        db["dec"] - da["dec"])) % 360.0)
                    pairs.append({
                        "indices": (ia, ib), "night": night[oa], "dt_days": dt,
                        "speed_deg_day": speed, "pa_deg": pa,
                        "score": float(da["snr"] + db["snr"] + min(sep, 30.0)),
                        "source": "ztf_diff_pair",
                    })
    pairs.sort(key=lambda p: -p["score"])
    seen, kept = set(), []
    for p in pairs:
        vbin = (int(p["speed_deg_day"] / 0.02), int(p["pa_deg"] / 10.0),
                p["night"], p["indices"][0] // 20)
        if vbin in seen:
            continue
        seen.add(vbin)
        kept.append(p)
        if len(kept) >= max_seeds:
            break
    return kept


def itf_seeds(fid: int, max_seeds: int = 100) -> list[dict[str, Any]]:
    """Real MPC ITF isolated same-night tracklets near this field."""
    p = MPC / "itf_near_tracklets.json"
    if not p.exists():
        return []
    rows = json.loads(p.read_text(encoding="utf-8"))
    out = []
    for r in rows:
        ranks = [int(x) for x in str(r.get("field_ranks", "")).split(";") if x]
        # field_ranks is not stored in tracklet json; approximate by sky proximity
        # to the field centre in the driver instead.
        out.append(r)
    return out


def exposure_index(dets: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    """Build per-exposure KD-trees and epoch arrays for fast gating."""
    by_exp: dict[str, list[int]] = {}
    for k, d in enumerate(dets):
        by_exp.setdefault(str(d["obsid"]), []).append(k)
    index = {}
    cosd = np.cos(np.radians(np.median([float(d["dec"]) for d in dets])))
    index = {"__cosd__": float(cosd)}
    for oid, idxs in by_exp.items():
        ra = np.array([float(dets[k]["ra"]) for k in idxs])
        dec = np.array([float(dets[k]["dec"]) for k in idxs])
        xy = np.column_stack([ra * cosd * 3600.0, dec * 3600.0])
        index[oid] = {
            "indices": np.array(idxs, dtype=int),
            "ra": ra, "dec": dec, "tree": cKDTree(xy),
            "jd": float(np.mean([dets[k]["mid_exposure_mjd"] for k in idxs])) + 2400000.5,
            "mjd": float(np.mean([dets[k]["mid_exposure_mjd"] for k in idxs])),
            "night": int(np.floor(np.mean([dets[k]["mid_exposure_mjd"] for k in idxs])) - 0.5),
        }
    return index


def associate_seed(
    seed: dict[str, Any], dets: list[dict[str, Any]], exp_index: dict[str, dict[str, Any]],
    exps_sorted: list[str], det_tree_all: dict[str, cKDTree],
    max_hyps: int = 60, sigma_arcsec: float = 0.35,
) -> tuple[list[OrbitFirstCandidate], dict[str, Any]]:
    """Admissible-region propagation + uncertainty-aware association for one seed."""
    ia, ib = seed["indices"]
    da, db = dets[ia], dets[ib]
    hyps = admissible_region(
        float(da["ra"]), float(da["dec"]), float(da["mid_exposure_mjd"]) + 2400000.5,
        float(db["ra"]), float(db["dec"]), float(db["mid_exposure_mjd"]) + 2400000.5,
        sigma_arcsec=max(sigma_arcsec, float(da["astrometric_sigma_arcsec"])),
    )
    stats = {"n_hyps": len(hyps), "n_prop": 0, "n_multi": 0}
    if not hyps:
        return [], stats
    jd_epochs = np.array([exp_index[o]["jd"] for o in exps_sorted])
    pred = propagate_hypotheses(hyps, jd_epochs)
    stats["n_prop"] = len(hyps) * len(jd_epochs)
    t0_jd = float(da["mid_exposure_mjd"]) + 2400000.5
    seed_obsids = {str(da["obsid"]), str(db["obsid"])}

    cosd = float(exp_index["__cosd__"])

    def quality_ok(d: dict[str, Any]) -> bool:
        if d.get("origin") == "itf":
            return True
        if any(tok in (d.get("qc_flags") or ()) for tok in BAD_QC):
            return False
        if d.get("origin") == "diff" and not bool(d.get("has_sci_counterpart", False)):
            return False
        return True

    # Stage 1 (statistical ranging / 3-angle IOD): for each admissible
    # hypothesis, look for a third-epoch detection inside the uncertainty-aware
    # gate (derived from the admissible-region prediction spread), then solve
    # the 2x2 (rho, rhodot) system to make the orbit pass through that epoch.
    from astra.tracking.astrometry import angular_separation_arcsec as _sep
    from astra.orbit.admissible_region import statistical_ranging_refine as _sr
    gates = np.full(len(jd_epochs), 12.0)
    for e_idx in range(len(jd_epochs)):
        med_ra = float(np.nanmedian(pred[:, e_idx, 0]))
        med_dec = float(np.nanmedian(pred[:, e_idx, 1]))
        if not (np.isfinite(med_ra) and np.isfinite(med_dec)):
            continue
        spread = np.array([
            _sep(pred[h_idx, e_idx, 0], pred[h_idx, e_idx, 1], med_ra, med_dec)
            if np.isfinite(pred[h_idx, e_idx, 0]) else np.nan
            for h_idx in range(len(hyps))
        ])
        p90 = float(np.nanpercentile(spread, 90)) if np.any(np.isfinite(spread)) else 0.0
        gates[e_idx] = float(min(600.0, max(12.0, 3.0 * sigma_arcsec + 2.0 * p90)))

    # Beam search over per-exposure options for each admissible hypothesis:
    # uncertainty-aware multi-night trajectory consistency (statistical
    # ranging likelihood approximated by a sum of normalised residuals plus
    # photometric consistency). Keeps top-K hypotheses per exposure.
    beam_width = 24
    ranging: list[tuple[float, AdmissibleHypothesis, tuple[int, ...]]] = []
    for h_idx, h in enumerate(hyps):
        beam: list[tuple[float, tuple[int, ...]]] = [(0.0, (ia, ib))]
        for e_idx, oid in enumerate(exps_sorted):
            if oid in seed_obsids:
                continue
            pra, pdec = pred[h_idx, e_idx]
            if not (np.isfinite(pra) and np.isfinite(pdec)):
                continue
            gate = gates[e_idx]
            ei = exp_index[oid]
            q = np.array([[pra * cosd * 3600.0, pdec * 3600.0]])
            options = []
            for j in det_tree_all[oid].query_ball_point(q[0], r=gate):
                k = int(ei["indices"][j])
                d = dets[k]
                if not quality_ok(d) or d.get("origin") not in ("diff", "itf"):
                    continue
                sep = float(_sep(pra, pdec, d["ra"], d["dec"]))
                dmag = 0.0
                if np.isfinite(d["mag"]) and np.isfinite(da["mag"]):
                    dmag = abs(float(d["mag"]) - float(da["mag"]))
                if dmag > 1.5:
                    continue
                cost = (sep / gate) ** 2 + 0.25 * (dmag / 0.5) ** 2
                options.append((cost, k))
            options.sort()
            options = options[:4]
            if not options:
                continue
            new_beam: list[tuple[float, tuple[int, ...]]] = []
            for c0, path in beam:
                for c1, k in options:
                    if k in path:
                        continue
                    new_beam.append((c0 + c1, path + (k,)))
            # Also allow paths that skip this exposure (weather / detection loss).
            new_beam.extend(beam)
            new_beam.sort(key=lambda x: x[0])
            beam = new_beam[:beam_width]
        for cost, path in beam:
            nights = len({int(np.floor(dets[k]["mid_exposure_mjd"] - 0.5)) for k in path})
            if nights >= 3 and len(path) >= 5:
                ranging.append((cost + h.chi2_seed * 0.01, h, path))
    ranging.sort(key=lambda x: x[0])
    stats["n_ranging"] = len(ranging)
    stats["n_multi"] = len(ranging)

    # Stage 2 (tight corroboration): propagate each statistically ranged
    # 3-epoch orbit to all exposures, collect tight-gate detections, and
    # perform a joint 6-parameter least-squares orbit fit.
    from astra.orbit.admissible_region import propagate_hypotheses as _ph
    out: list[OrbitFirstCandidate] = []
    seen: set[tuple[int, ...]] = set()
    for cost0, h, path in ranging[:max_hyps]:
        # 6D preliminary orbit fit from the beam-selected multi-night track.
        x, rms_beam, _, _ = refine_orbit_state(dets, list(path), h.state.copy(),
                                               h.epoch_jd_tdb, jd_epochs, max_nfev=90)
        if not (np.isfinite(rms_beam) and rms_beam <= 20.0):
            continue
        try:
            a0, e0, inc0, om0, w0, ma0 = state_to_elements(x[:3], x[3:], h.epoch_jd_tdb)
        except ValueError:
            continue
        dummy = AdmissibleHypothesis(h.rho_au, h.rhodot_au_day, x,
                                     a0, e0, inc0, om0, w0, ma0, h.epoch_jd_tdb, 0.0)
        rp = _ph([dummy], jd_epochs)[0]
        assoc = {ia, ib}
        for e_idx, oid in enumerate(exps_sorted):
            if oid in seed_obsids:
                continue
            pra, pdec = rp[e_idx]
            if not (np.isfinite(pra) and np.isfinite(pdec)):
                continue
            dt_days = abs(jd_epochs[e_idx] - t0_jd)
            gate = min(8.0, max(2.5, 3.0 * sigma_arcsec + 0.08 * dt_days))
            ei = exp_index[oid]
            q = np.array([[pra * cosd * 3600.0, pdec * 3600.0]])
            for j in det_tree_all[oid].query_ball_point(q[0], r=gate):
                k = int(ei["indices"][j])
                d = dets[k]
                if quality_ok(d) and d.get("origin") in ("diff", "itf") and float(
                        angular_separation_arcsec(pra, pdec, d["ra"], d["dec"])) <= gate:
                    assoc.add(k)
        idxs = tuple(sorted(assoc))
        if idxs in seen or len(idxs) < 5:
            continue
        seen.add(idxs)
        x, rms, chi2, seps = refine_orbit_state(dets, list(idxs), x,
                                                h.epoch_jd_tdb, jd_epochs)
        if not (np.isfinite(rms) and rms <= 0.9 and len(seps) == len(idxs)):
            continue
        try:
            a, e, inc, om, w, ma = state_to_elements(x[:3], x[3:], h.epoch_jd_tdb)
        except ValueError:
            continue
        nights = int(len({int(np.floor(dets[k]["mid_exposure_mjd"] - 0.5)) for k in idxs}))
        n_diff = sum(1 for k in idxs if dets[k].get("origin") == "diff")
        mjds = [float(dets[k]["mid_exposure_mjd"]) for k in idxs]
        baseline = max(mjds) - min(mjds)
        if not (nights >= 3 and n_diff >= 2 and 0.8 <= a <= 30.0 and e < 0.85
                and baseline <= 200.0):
            continue
        # Bayesian posterior over statistically ranged hypotheses that
        # converged to this association (importance weights exp(-cost/2)).
        group = [(c, hh) for c, hh, _ in ranging if c <= cost0 + 1.0]
        costs = np.array([c for c, _ in group])
        weights = np.exp(-0.5 * (costs - np.min(costs)))
        norm = float(np.sum(weights))
        posterior_w = norm / max(1, len(hyps))
        rhos = np.array([hh.rho_au for _, hh in group])
        rdot = np.array([hh.rhodot_au_day for _, hh in group])
        r_mean = float(np.sum(weights * rhos) / norm)
        r_std = float(np.sqrt(np.sum(weights * (rhos - r_mean) ** 2) / norm))
        rd_mean = float(np.sum(weights * rdot) / norm)
        rd_std = float(np.sqrt(np.sum(weights * (rdot - rd_mean) ** 2) / norm))
        p_ch = p_chance_alignment(
            n_dets=len(dets), area_arcsec2=900.0 * 900.0,
            gate_arcsec=3.0, n_epochs=nights,
            n_hypotheses=len(hyps), n_seed_pairs=max(1, seed.get("rank", 1)),
            n_associated=len(idxs),
        )
        out.append(OrbitFirstCandidate(
            seed_indices=seed["indices"], detection_indices=list(idxs),
            n_nights=nights, baseline_days=float(baseline),
            rms_arcsec=float(rms), reduced_chi2=float(chi2 / max(2 * len(idxs) - 6, 1)),
            max_residual_arcsec=float(np.max(seps)),
            p_chance=float(p_ch), posterior_weight=float(posterior_w),
            a_au=float(a), e=float(e), inc_deg=float(inc), om_deg=float(om),
            w_deg=float(w), ma_deg=float(ma), epoch_jd_tdb=float(h.epoch_jd_tdb),
            rho_au=r_mean, rhodot_au_day=rd_mean,
            orbit_uncertainty={"rho_std_au": r_std, "rhodot_std_au_day": rd_std,
                               "n_posterior_hypotheses": len(group),
                               "posterior_mass": float(posterior_w)},
            residuals_arcsec=[float(s) for s in seps],
        ))
    return out, stats


def run_field(fid: int, max_seeds: int = 200, randomize: bool = False,
              seed: int = 0, use_diff: bool = True) -> dict[str, Any]:
    t0 = time.time()
    dets, det_df, meta = field_detections(fid, randomize=randomize, seed=seed)
    exp_index = exposure_index(dets)
    exps_sorted = sorted((o for o in exp_index if o != "__cosd__"),
                         key=lambda o: exp_index[o]["jd"])
    det_tree_all = {o: exp_index[o]["tree"] for o in exps_sorted}
    seeds = seed_pairs(dets, max_seeds=max_seeds, use_diff=use_diff)
    LOGGER.info("Field %02d: %d detections, %d exposures, %d seeds",
                fid, len(dets), len(exps_sorted), len(seeds))
    all_cands: dict[tuple[int, ...], OrbitFirstCandidate] = {}
    agg = {"n_hyps": 0, "n_prop": 0, "n_multi": 0}
    for rank, s in enumerate(seeds):
        s["rank"] = rank + 1
        cands, st = associate_seed_orbit_first(s, dets, exp_index, exps_sorted, det_tree_all,
                                               max_iod=40)
        for k in ("n_hyps", "n_prop", "n_multi"):
            agg[k] += st[k]
        for c in cands:
            key = tuple(c.detection_indices)
            if key not in all_cands or c.rms_arcsec < all_cands[key].rms_arcsec:
                all_cands[key] = c
    cands = sorted(all_cands.values(), key=lambda c: (c.p_chance, c.rms_arcsec))
    out = {
        "field_rank": fid, "randomized": randomize,
        "meta": meta, "n_seeds": len(seeds), "association_stats": agg,
        "n_candidates": len(cands),
        "elapsed_s": round(time.time() - t0, 1),
        "candidates": [c.to_dict() for c in cands[:50]],
    }
    OUT.mkdir(parents=True, exist_ok=True)
    tag = "null" if randomize else "orbit_first"
    (OUT / f"field_{fid:02d}_{tag}.json").write_text(
        json.dumps(out, indent=2, default=str), encoding="utf-8"
    )
    LOGGER.info("Field %02d: %d orbit-first candidates (%.1fs, %d hypotheses)",
                fid, len(cands), out["elapsed_s"], agg["n_prop"])
    return out


def validate() -> dict[str, Any]:
    """Synthetic injection recovery into real field-05 exposure geometry."""
    dets, _, _ = field_detections(5)
    exp_index = exposure_index(dets)
    exps_sorted = sorted((o for o in exp_index if o != "__cosd__"),
                         key=lambda o: exp_index[o]["jd"])
    rng = np.random.default_rng(20261227)
    # Pick a real orbit-like trajectory: a=2.6 au, e=0.12, i=8 deg.
    from astra.orbit.kepler import elements_to_state, predict_topocentric, utc_jd_to_tdb
    # Elements chosen so the synthetic object transits the centre of field 05
    # (RA ~37.2, Dec ~+15.0) on three consecutive observing nights.
    a, e, inc, om, w, ma0 = 2.6, 0.12, 8.0, 219.0, 25.0, 45.75
    epoch = float(utc_jd_to_tdb(exp_index[exps_sorted[0]]["jd"]))
    jd = np.array([exp_index[o]["jd"] for o in exps_sorted])
    pra, pdec, _ = predict_topocentric(a, e, inc, om, w, ma0, epoch, jd)
    # Inject 3-point pairs on 3 nights with 0.35 arcsec Gaussian noise.
    injected = []
    nights = sorted({exp_index[o]["night"] for o in exps_sorted})
    multi = [n for n in nights
             if sum(1 for o in exps_sorted if exp_index[o]["night"] == n) >= 2]
    chosen_nights = multi[:3]
    for night in chosen_nights:
        eo = [o for o in exps_sorted if exp_index[o]["night"] == night]
        for o in eo[:2]:
            i = exps_sorted.index(o)
            injected.append({
                "obsid": o, "mid_exposure_mjd": exp_index[o]["mjd"],
                "ra": float(pra[i] + rng.normal(0, 0.35 / 3600.0) / max(np.cos(np.radians(pdec[i])), 0.1)),
                "dec": float(pdec[i] + rng.normal(0, 0.35 / 3600.0)),
                "astrometric_sigma_arcsec": 0.35, "snr": 8.0, "fwhm_pix": 3.0,
                "mag": 20.5, "origin": "diff", "has_sci_counterpart": True,
                "qc_flags": (), "field_rank": 5,
            })
    dets_clean = [d for d in dets if d["origin"] != "diff" or d["has_sci_counterpart"]]
    dets_all = dets_clean + injected
    idx0 = len(dets_clean)
    s = {"indices": (idx0, idx0 + 1), "night": exp_index[injected[0]["obsid"]]["night"],
         "rank": 1}
    ei = exposure_index(dets_all)
    exps2 = sorted((o for o in ei if o != "__cosd__"), key=lambda o: ei[o]["jd"])
    trees = {o: ei[o]["tree"] for o in exps2}
    from astra.orbit.orbit_first_engine import associate_seed_orbit_first
    cands, st = associate_seed_orbit_first(s, dets_all, ei, exps2, trees)
    best = min((c for c in cands), key=lambda c: c.rms_arcsec, default=None)
    result = {
        "n_injected": len(injected), "n_seed_hypotheses": st["n_hyps"],
        "n_candidates": len(cands),
        "recovered": best is not None,
        "best_rms_arcsec": best.rms_arcsec if best else None,
        "best_a_au": best.a_au if best else None,
        "best_e": best.e if best else None,
        "best_n_detections": len(best.detection_indices) if best else 0,
    }
    (OUT / "validation_injection.json").mkdir(parents=True, exist_ok=True) if False else None
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "validation_injection.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--null", action="store_true")
    ap.add_argument("--fields", default="1-9")
    ap.add_argument("--max-seeds", type=int, default=200)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    if args.validate:
        print(json.dumps(validate(), indent=2))
    wanted = []
    for part in args.fields.split(","):
        if "-" in part:
            a, b = part.split("-"); wanted.extend(range(int(a), int(b) + 1))
        elif part.strip():
            wanted.append(int(part))
    if args.run:
        for fid in sorted(set(wanted)):
            if (PROC / f"field_{fid:02d}" / "detections.csv").exists():
                run_field(fid, max_seeds=args.max_seeds)
    if args.null:
        for fid in sorted(set(wanted)):
            if (PROC / f"field_{fid:02d}" / "detections.csv").exists():
                run_field(fid, max_seeds=args.max_seeds, randomize=True, seed=args.seed)


if __name__ == "__main__":
    main()
