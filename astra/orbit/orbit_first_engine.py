"""NYENYEZI-003 orbit-first multi-night association engine.

Combines admissible-region range/rangerate sampling, uncertainty-aware gates
from the prediction spread, multi-night velocity consistency, and 6-parameter
preliminary orbit determination with Bayesian posterior weights. Designed for
sparse cadences (2-3 exposures per night) where nearest-neighbour tracklet
linking fails.
"""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from astra.orbit.admissible_region import (
    AdmissibleHypothesis, OrbitFirstCandidate, admissible_region,
    p_chance_alignment, propagate_hypotheses, refine_orbit_state,
)
from astra.tracking.astrometry import angular_separation_arcsec
from astra.tracking.cross_night import state_to_elements

LOGGER = logging.getLogger(__name__)
BAD_QC = ("sub_psf_fwhm_cosmic_ray_suspect", "extended_or_streak",
          "very_bright_saturated_suspect", "outside_cutout", "near_boundary")


def assoc_quality(d: dict[str, Any]) -> bool:
    if d.get("origin") == "itf":
        return True
    if any(tok in (d.get("qc_flags") or ()) for tok in BAD_QC):
        return False
    if d.get("origin") == "diff" and not bool(d.get("has_sci_counterpart", False)):
        return False
    return True


def associate_seed_orbit_first(
    seed: dict[str, Any],
    dets: list[dict[str, Any]],
    exp_index: dict[str, Any],
    exps_sorted: list[str],
    trees: dict[str, cKDTree],
    max_iod: int = 80,
    sigma_arcsec: float = 0.35,
) -> tuple[list[OrbitFirstCandidate], dict[str, Any]]:
    """Orbit-first association from one same-night detection pair."""
    ia, ib = seed["indices"]
    da, db = dets[ia], dets[ib]
    jd_a = float(da["mid_exposure_mjd"]) + 2400000.5
    jd_b = float(db["mid_exposure_mjd"]) + 2400000.5
    hyps = admissible_region(
        float(da["ra"]), float(da["dec"]), jd_a,
        float(db["ra"]), float(db["dec"]), jd_b,
        sigma_arcsec=max(sigma_arcsec, float(da["astrometric_sigma_arcsec"])),
    )
    stats = {"n_hyps": len(hyps), "n_prop": len(hyps) * len(exps_sorted),
             "n_iod": 0, "n_multi": 0, "reject": {}}
    if not hyps:
        return [], stats
    jd_epochs = np.array([exp_index[o]["jd"] for o in exps_sorted])
    pred = propagate_hypotheses(hyps, jd_epochs)
    cosd = float(exp_index["__cosd__"])
    seed_obsids = {str(da["obsid"]), str(db["obsid"])}

    # Adaptive gates from the admissible-region prediction spread.
    gates = np.full(len(jd_epochs), 12.0)
    for e in range(len(jd_epochs)):
        med_ra, med_dec = float(np.nanmedian(pred[:, e, 0])), float(np.nanmedian(pred[:, e, 1]))
        if not (np.isfinite(med_ra) and np.isfinite(med_dec)):
            continue
        spread = np.array([
            angular_separation_arcsec(pred[h, e, 0], pred[h, e, 1], med_ra, med_dec)
            if np.isfinite(pred[h, e, 0]) else np.nan for h in range(len(hyps))
        ])
        p90 = float(np.nanpercentile(spread, 90)) if np.any(np.isfinite(spread)) else 0.0
        gates[e] = float(min(600.0, max(6.0, 3.0 * sigma_arcsec + 2.0 * p90)))

    # Per-exposure candidate options (nearest quality-clean diff/ITF sources).
    options: dict[int, list[tuple[float, int]]] = {}
    for e, oid in enumerate(exps_sorted):
        if oid in seed_obsids or not (0.2 <= abs(jd_epochs[e] - jd_a) <= 45.0):
            continue
        ei = exp_index[oid]
        # Collect unique detection indices with best normalised separation.
        best: dict[int, float] = {}
        for h_idx in range(len(hyps)):
            pra, pdec = pred[h_idx, e]
            if not (np.isfinite(pra) and np.isfinite(pdec)):
                continue
            q = np.array([[pra * cosd * 3600.0, pdec * 3600.0]])
            for j in trees[oid].query_ball_point(q[0], r=gates[e]):
                k = int(ei["indices"][j])
                d = dets[k]
                if not assoc_quality(d) or d.get("origin") not in ("diff", "itf"):
                    continue
                sep = float(angular_separation_arcsec(pra, pdec, d["ra"], d["dec"]))
                if sep > gates[e]:
                    continue
                if np.isfinite(d["mag"]) and np.isfinite(da["mag"]) \
                        and abs(float(d["mag"]) - float(da["mag"])) > 1.0:
                    continue
                c = sep / max(gates[e], 1.0)
                if k not in best or c < best[k]:
                    best[k] = c
        if best:
            options[e] = [(c, k) for k, c in sorted(best.items(), key=lambda x: x[1])[:12]]

    # Anchor epochs on distinct nights (prefer 1-30 day baselines).
    stats["options_sizes"] = {e: len(v) for e, v in options.items()}
    anchor_epochs = sorted(options, key=lambda e: abs(jd_epochs[e] - jd_a))
    pairs = []
    for ii, e2 in enumerate(anchor_epochs):
        for e3 in anchor_epochs[ii + 1:]:
            if exp_index[exps_sorted[e2]]["night"] == exp_index[exps_sorted[e3]]["night"]:
                continue
            dt2 = abs(jd_epochs[e2] - jd_a)
            if not (0.3 <= dt2 <= 30.0):
                continue
            pairs.append((dt2, e2, e3))
    pairs.sort()

    def best_hyp_for(k2: int, e2: int) -> AdmissibleHypothesis:
        d2 = dets[k2]
        best_h, best_sep = hyps[0], np.inf
        for h_idx, h in enumerate(hyps):
            pra, pdec = pred[h_idx, e2]
            if not np.isfinite(pra):
                continue
            sep = float(angular_separation_arcsec(pra, pdec, d2["ra"], d2["dec"]))
            if sep < best_sep:
                best_sep, best_h = sep, h
        return best_h

    # Statistical-ranging prior: for each anchor pair of nights, score every
    # (detection2, detection3) combination against the FULL admissible region
    # (best hypothesis), then only run 6D orbit fits on the top combinations.
    ranked_triples: list[tuple[float, int, int, int]] = []
    for _, e2, e3 in pairs:
        if exp_index[exps_sorted[e2]]["night"] == exp_index[exps_sorted[e3]]["night"]:
            continue
        o2, o3 = options.get(e2, []), options.get(e3, [])
        if not o2 or not o3:
            continue
        ra2 = np.array([float(dets[k]["ra"]) for _, k in o2])
        dec2 = np.array([float(dets[k]["dec"]) for _, k in o2])
        ra3 = np.array([float(dets[k]["ra"]) for _, k in o3])
        dec3 = np.array([float(dets[k]["dec"]) for _, k in o3])
        combo_cost = np.full((len(o2), len(o3)), np.inf)
        for h_idx, h in enumerate(hyps):
            p2ra, p2dec = pred[h_idx, e2]
            p3ra, p3dec = pred[h_idx, e3]
            if not (np.isfinite(p2ra) and np.isfinite(p3ra)):
                continue
            s2 = np.asarray(angular_separation_arcsec(
                np.full_like(ra2, p2ra), np.full_like(dec2, p2dec), ra2, dec2)) / gates[e2]
            s3 = np.asarray(angular_separation_arcsec(
                np.full_like(ra3, p3ra), np.full_like(dec3, p3dec), ra3, dec3)) / gates[e3]
            c = (s2[:, None] ** 2 + s3[None, :] ** 2 + 0.01 * h.chi2_seed)
            combo_cost = np.minimum(combo_cost, c)
        for i2 in range(len(o2)):
            for i3 in range(len(o3)):
                ranked_triples.append((float(combo_cost[i2, i3]), e2, o2[i2][1], o3[i3][1]))
    ranked_triples.sort(key=lambda x: x[0])
    stats["n_ranked_triples"] = len(ranked_triples)

    out: list[OrbitFirstCandidate] = []
    seen: set[tuple[int, ...]] = set()
    for cost_prior, e2, k2, k3 in ranked_triples[:max_iod]:
        def rej(name: str) -> None:
            stats["reject"][name] = stats["reject"].get(name, 0) + 1
        if k3 == k2:
            rej("same_det")
            continue
        stats["n_iod"] += 1
        d2, d3 = dets[k2], dets[k3]
        # Magnitude consistency across all four detections.
        mags = [float(d["mag"]) for d in (da, db, d2, d3) if np.isfinite(d["mag"])]
        if mags and (max(mags) - min(mags)) > 0.9:
            rej("mag")
            continue
        # Multi-night approximate velocity consistency (curvature-aware).
        dt12 = jd_epochs[e2] - jd_a
        dt23 = jd_epochs[e3] - jd_epochs[e2]
        if dt12 <= 0 or dt23 <= 0:
            rej("dt")
            continue
        cosd_a = max(np.cos(np.radians(float(da["dec"]))), 0.1)
        v12_r = ((float(d2["ra"]) - float(da["ra"]) + 180.0) % 360.0 - 180.0) * cosd_a / dt12
        v12_d = (float(d2["dec"]) - float(da["dec"])) / dt12
        cosd_2 = max(np.cos(np.radians(float(d2["dec"]))), 0.1)
        v23_r = ((float(d3["ra"]) - float(d2["ra"]) + 180.0) % 360.0 - 180.0) * cosd_2 / dt23
        v23_d = (float(d3["dec"]) - float(d2["dec"])) / dt23
        dv = float(np.hypot(v12_r - v23_r, v12_d - v23_d))
        if dv > 0.06 + 0.005 * (dt12 + dt23):
            rej("velocity")
            continue
        h0 = best_hyp_for(k2, e2)
        path = (ia, ib, k2, k3)
        x, rms4, _, _ = refine_orbit_state(
            dets, list(path), h0.state.copy(), h0.epoch_jd_tdb,
            jd_epochs, max_nfev=70,
        )
        if not (np.isfinite(rms4) and rms4 <= 3.0):
            rej("4pt_orbit")
            continue
        try:
            a0, e0, i0, o0, w0, m0 = state_to_elements(x[:3], x[3:], h0.epoch_jd_tdb)
        except ValueError:
            continue
        dummy = AdmissibleHypothesis(h0.rho_au, h0.rhodot_au_day, x,
                                     a0, e0, i0, o0, w0, m0, h0.epoch_jd_tdb, 0.0)
        rp = propagate_hypotheses([dummy], jd_epochs)[0]
        assoc = set(path)
        for e, oid in enumerate(exps_sorted):
            if oid in seed_obsids:
                continue
            pra, pdec = rp[e]
            if not np.isfinite(pra):
                continue
            gate = min(12.0, max(3.0, 3.0 * sigma_arcsec + 0.08 * abs(jd_epochs[e] - jd_a)))
            ei = exp_index[oid]
            q = np.array([[pra * cosd * 3600.0, pdec * 3600.0]])
            for j in trees[oid].query_ball_point(q[0], r=gate):
                k = int(ei["indices"][j])
                d = dets[k]
                if assoc_quality(d) and d.get("origin") in ("diff", "itf") \
                        and float(angular_separation_arcsec(pra, pdec, d["ra"], d["dec"])) <= gate:
                    assoc.add(k)
        idxs = tuple(sorted(assoc))
        if idxs in seen or len(idxs) < 5:
            rej("tight_assoc")
            continue
        seen.add(idxs)
        x, rms, chi2, seps = refine_orbit_state(
            dets, list(idxs), x, h0.epoch_jd_tdb, jd_epochs,
        )
        if not (np.isfinite(rms) and rms <= 0.9 and len(seps) == len(idxs)):
            rej("final_fit")
            continue
        try:
            a, e, inc, om, w, ma = state_to_elements(x[:3], x[3:], h0.epoch_jd_tdb)
        except ValueError:
            rej("elements")
            continue
        nights = int(len({int(np.floor(dets[k]["mid_exposure_mjd"] - 0.5)) for k in idxs}))
        n_diff = sum(1 for k in idxs if dets[k].get("origin") in ("diff", "itf"))
        mjds = [float(dets[k]["mid_exposure_mjd"]) for k in idxs]
        baseline = max(mjds) - min(mjds)
        if not (nights >= 3 and n_diff >= 2 and 0.8 <= a <= 30.0 and e < 0.85
                and baseline <= 200.0):
            rej("physical")
            continue
        stats["n_multi"] += 1
        p_ch = p_chance_alignment(
            n_dets=len(dets), area_arcsec2=900.0 * 900.0,
            gate_arcsec=3.0, n_epochs=nights,
            n_hypotheses=len(hyps), n_seed_pairs=max(1, seed.get("rank", 1)),
            n_associated=len(idxs),
        )
        rho_post = float(np.mean([h.rho_au for h in hyps]))
        rdot_post = float(np.mean([h.rhodot_au_day for h in hyps]))
        out.append(OrbitFirstCandidate(
            seed_indices=seed["indices"], detection_indices=list(idxs),
            n_nights=nights, baseline_days=float(baseline),
            rms_arcsec=float(rms),
            reduced_chi2=float(chi2 / max(2 * len(idxs) - 6, 1)),
            max_residual_arcsec=float(np.max(seps)),
            p_chance=float(p_ch),
            posterior_weight=float(np.exp(-0.5 * cost_prior)),
            a_au=float(a), e=float(e), inc_deg=float(inc),
            om_deg=float(om), w_deg=float(w), ma_deg=float(ma),
            epoch_jd_tdb=float(h0.epoch_jd_tdb),
            rho_au=rho_post, rhodot_au_day=rdot_post,
            orbit_uncertainty={
                "rho_std_au": float(np.std([h.rho_au for h in hyps])),
                "rhodot_std_au_day": float(np.std([h.rhodot_au_day for h in hyps])),
                "n_admissible_hypotheses": len(hyps),
            },
            residuals_arcsec=[float(s) for s in seps],
        ))
    return out, stats
