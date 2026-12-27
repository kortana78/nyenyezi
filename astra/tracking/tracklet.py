"""Multi-epoch linear tracklet association with constrained RANSAC consensus.

The hypothesis generator is deterministic and vectorised. Consecutive exposure
pairs yield candidate tangent-plane velocities within physically plausible
main-belt angular-speed bounds; each hypothesis is tested against all other
exposures with a KD-tree consensus vote (RANSAC-style). The winning consensus
is refined by weighted least squares and validated with residual RMS and
reduced chi-squared.

Uniform random RANSAC is also provided (:func:`ransac_linear_tracklet`) for
methodological comparison and unit testing.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import logging

import numpy as np
from scipy.spatial import cKDTree

from astra.tracking.astrometry import (
    LinearFit,
    fit_linear_tracklet,
    sky_to_tangent,
)

LOGGER = logging.getLogger(__name__)
ARCSEC_PER_DEG = 3600.0


@dataclass
class TrackletCandidate:
    tracklet_id: str
    detection_indices: list[int]
    obsids: list[str]
    mjds: list[float]
    ra_deg: list[float]
    dec_deg: list[float]
    sigma_arcsec: list[float]
    fit: LinearFit
    status: str = "tracklet_candidate"
    crossmatch: dict = field(default_factory=dict)

    def to_dict(self) -> dict:
        return {
            "tracklet_id": self.tracklet_id,
            "detection_indices": self.detection_indices,
            "obsids": self.obsids,
            "mjds": self.mjds,
            "ra_deg": self.ra_deg,
            "dec_deg": self.dec_deg,
            "sigma_arcsec": self.sigma_arcsec,
            "status": self.status,
            "crossmatch": self.crossmatch,
            "fit": {
                "dxi_dt": self.fit.dxi_dt,
                "deta_dt": self.fit.deta_dt,
                "speed_arcsec_per_day": self.fit.speed_arcsec_per_day,
                "speed_arcsec_per_hour": self.fit.speed_arcsec_per_hour,
                "position_angle_deg": self.fit.position_angle_deg,
                "residual_rms_arcsec": self.fit.residual_rms_arcsec,
                "chi2": self.fit.chi2,
                "dof": self.fit.dof,
                "n_points": self.fit.n_points,
            },
        }


def ransac_linear_tracklet(
    mjds: np.ndarray,
    xi: np.ndarray,
    eta: np.ndarray,
    sigma: np.ndarray,
    tolerance_arcsec: float = 3.0,
    n_iterations: int = 200,
    min_inliers: int = 3,
    rng: np.random.Generator | None = None,
) -> tuple[np.ndarray, LinearFit | None]:
    """Uniform random RANSAC for a 2D linear tracklet in a tangent plane.

    Returns ``(inlier_indices, fit)`` (``fit`` uses the plane's tangent point
    at RA=Dec=0; call :func:`find_tracklets` for sky-level fits).
    """
    rng = rng or np.random.default_rng(0)
    n = len(mjds)
    if n < min_inliers:
        return np.array([], dtype=int), None
    best_inliers = np.array([], dtype=int)
    best_score = np.inf
    for _ in range(n_iterations):
        seed = rng.choice(n, size=2, replace=False)
        dt = mjds[seed[1]] - mjds[seed[0]]
        if abs(dt) < 1e-8:
            continue
        vx = (xi[seed[1]] - xi[seed[0]]) / dt
        vy = (eta[seed[1]] - eta[seed[0]]) / dt
        x0 = xi[seed[0]] - vx * mjds[seed[0]]
        y0 = eta[seed[0]] - vy * mjds[seed[0]]
        resid = np.hypot(xi - (x0 + vx * mjds), eta - (y0 + vy * mjds))
        inliers = np.flatnonzero(resid <= tolerance_arcsec + 2.0 * sigma)
        if len(inliers) < min_inliers:
            continue
        score = float(np.mean(resid[inliers] ** 2))
        if score < best_score:
            best_score = score
            best_inliers = inliers
    if len(best_inliers) == 0:
        return best_inliers, None
    ref = float(np.mean(mjds[best_inliers]))
    A = np.column_stack([np.ones(len(best_inliers)), mjds[best_inliers] - ref])
    w = 1.0 / sigma[best_inliers] ** 2
    cov = np.linalg.inv(A.T @ (w[:, None] * A))
    bx = cov @ (A.T @ (w * xi[best_inliers]))
    by = cov @ (A.T @ (w * eta[best_inliers]))
    rx = xi[best_inliers] - A @ bx
    ry = eta[best_inliers] - A @ by
    chi2 = float(np.sum(w * (rx ** 2 + ry ** 2)))
    fit = LinearFit(
        xi0=bx[0], eta0=by[0], dxi_dt=bx[1], deta_dt=by[1], ref_mjd=ref,
        residual_rms_arcsec=float(np.sqrt(np.mean(rx ** 2 + ry ** 2))),
        chi2=chi2, dof=max(2 * len(best_inliers) - 4, 1), n_points=len(best_inliers),
        speed_arcsec_per_day=float(np.hypot(bx[1], by[1])),
        speed_arcsec_per_hour=float(np.hypot(bx[1], by[1])) / 24.0,
        position_angle_deg=float(np.degrees(np.arctan2(bx[1], by[1])) % 360.0),
        dxi_dt_err=float(np.sqrt(cov[1, 1])), deta_dt_err=float(np.sqrt(cov[1, 1])),
        tangent_ra_deg=0.0, tangent_dec_deg=0.0,
    )
    return best_inliers, fit


def _prepare_detections(detections: list[dict], ra0: float, dec0: float):
    mjds = np.array([d["mid_exposure_mjd"] for d in detections], dtype=np.float64)
    ra = np.array([d["ra"] for d in detections], dtype=np.float64)
    dec = np.array([d["dec"] for d in detections], dtype=np.float64)
    sigma = np.array([d["astrometric_sigma_arcsec"] for d in detections], dtype=np.float64)
    xi, eta = sky_to_tangent(ra, dec, ra0, dec0)
    return mjds, ra, dec, sigma, xi, eta


def find_tracklets(
    detections: list[dict],
    ransac_iterations: int = 2000,
    tolerance_arcsec: float = 3.0,
    min_observations: int = 3,
    max_residual_rms_arcsec: float = 2.5,
    chi2_dof_max: float = 4.0,
    min_speed_deg_per_day: float = 0.001,
    max_speed_deg_per_day: float = 1.0,
    association_sigma: float = 3.0,
    min_time_baseline_hours: float = 0.2,
    max_time_baseline_days: float = 0.6,
    seed: int | None = None,
) -> list[TrackletCandidate]:
    """Find linear moving-object tracklets across multiple exposures.

    Consecutive exposure pairs separated by at most ``max_time_baseline_days``
    seed velocity hypotheses. Each hypothesis votes across all exposures via
    KD-tree nearest-neighbour consensus, then undergoes weighted least-squares
    refinement and residual/chi-squared quality control.
    """
    if len(detections) < min_observations:
        return []
    ra0 = float(np.median([d["ra"] for d in detections]))
    dec0 = float(np.median([d["dec"] for d in detections]))
    mjds, ra, dec, sigma, xi, eta = _prepare_detections(detections, ra0, dec0)
    groups: dict[str, list[int]] = {}
    for i, d in enumerate(detections):
        groups.setdefault(d["obsid"], []).append(i)
    exposure_ids = sorted(groups.keys(), key=lambda o: float(np.mean(mjds[groups[o]])))
    exp_mjd = {oid: float(np.mean(mjds[groups[oid]])) for oid in exposure_ids}
    trees = {
        oid: cKDTree(np.column_stack([xi[groups[oid]], eta[groups[oid]]]))
        for oid in exposure_ids
    }
    sigma = np.where(np.isfinite(sigma) & (sigma > 0), sigma, 0.3)

    min_speed = min_speed_deg_per_day * ARCSEC_PER_DEG
    max_speed = max_speed_deg_per_day * ARCSEC_PER_DEG
    used: set[int] = set()
    used_mask = np.zeros(len(detections), dtype=bool)
    tracklets: list[TrackletCandidate] = []

    for idx_a in range(len(exposure_ids) - 1):
        oid_a = exposure_ids[idx_a]
        oid_b = exposure_ids[idx_a + 1]
        dt_ab = exp_mjd[oid_b] - exp_mjd[oid_a]
        if dt_ab <= 1e-6 or dt_ab > max_time_baseline_days:
            continue
        ia = np.array([k for k in groups[oid_a] if k not in used], dtype=int)
        ib = np.array([k for k in groups[oid_b] if k not in used], dtype=int)
        if len(ia) == 0 or len(ib) == 0:
            continue

        # Vectorised hypothesis generation over all detection pairs (A, B).
        dt = mjds[ib][None, :] - mjds[ia][:, None]
        dxi = xi[ib][None, :] - xi[ia][:, None]
        deta = eta[ib][None, :] - eta[ia][:, None]
        with np.errstate(divide="ignore", invalid="ignore"):
            vx = np.where(dt > 1e-6, dxi / dt, np.nan)
            vy = np.where(dt > 1e-6, deta / dt, np.nan)
        speed = np.hypot(vx, vy)
        valid = (dt > 1e-6) & (dt <= max_time_baseline_days) & (speed >= min_speed) & (speed <= max_speed)
        rows, cols = np.nonzero(valid)
        if len(rows) == 0:
            continue
        i_arr = ia[rows]
        j_arr = ib[cols]
        vx_arr = vx[rows, cols]
        vy_arr = vy[rows, cols]
        n_pairs = len(i_arr)

        # Consensus vote across every other exposure; retain up to 3 candidate
        # neighbours per exposure so a nearby star cannot preempt the true
        # moving object in dense star fields.
        n_best = 3
        votes = np.zeros(n_pairs, dtype=np.int16)
        match_idx: dict[str, np.ndarray] = {}
        tol_base = tolerance_arcsec + association_sigma * np.max(sigma[i_arr]) * 0.35
        for oid_c in exposure_ids:
            if oid_c in (oid_a, oid_b):
                continue
            gc = np.asarray(groups[oid_c], dtype=int)  # KDTree built over this exact array
            if len(gc) == 0:
                match_idx[oid_c] = np.full((n_pairs, n_best), -1, dtype=int)
                continue
            t_c = exp_mjd[oid_c]
            px = xi[i_arr] + vx_arr * (t_c - mjds[i_arr])
            py = eta[i_arr] + vy_arr * (t_c - mjds[i_arr])
            dist, k_local = trees[oid_c].query(
                np.column_stack([px, py]), k=min(n_best, len(gc)),
                distance_upper_bound=tol_base,
            )
            if k_local.ndim == 1:
                dist = dist[:, None]
                k_local = k_local[:, None]
            n_valid = min(n_best, len(gc))
            k_global = np.full((n_pairs, n_best), -1, dtype=int)
            hit = np.zeros((n_pairs, n_best), dtype=bool)
            for col in range(n_valid):
                kg = np.where(k_local[:, col] < len(gc), gc[np.minimum(k_local[:, col], len(gc) - 1)], -1)
                tol = tolerance_arcsec + association_sigma * np.hypot(
                    sigma[i_arr], sigma[np.maximum(kg, 0)]
                )
                ok = (kg >= 0) & (dist[:, col] <= tol) & ~used_mask[np.maximum(kg, 0)]
                ok &= (kg >= 0)
                k_global[:, col] = np.where(ok, kg, -1)
                hit[:, col] = ok
            votes += np.sum(hit, axis=1).astype(np.int16)
            match_idx[oid_c] = k_global

        threshold = max(min_observations - 2, 1)
        promising = np.flatnonzero(votes >= threshold)
        if len(promising) == 0:
            continue
        # Prefer hypotheses with the widest consensus across epochs.
        promising = promising[np.argsort(-votes[promising], kind="stable")]

        from itertools import product

        for p in promising:
            i, j = int(i_arr[p]), int(j_arr[p])
            if i in used or j in used:
                continue
            per_exp_options = []
            for oid_c, k_mat in match_idx.items():
                opts = [int(v) for v in k_mat[p] if v >= 0 and v not in used and v not in (i, j)]
                if opts:
                    per_exp_options.append(opts)
            best_candidate: tuple[list[int], LinearFit] | None = None
            for extra in product(*per_exp_options[:3]):
                inliers = sorted(set([i, j, *extra]), key=lambda k: mjds[k])
                if len(inliers) < min_observations or len({detections[k]["obsid"] for k in inliers}) < min_observations:
                    continue
                baseline_hr = (mjds[inliers[-1]] - mjds[inliers[0]]) * 24.0
                if baseline_hr < min_time_baseline_hours:
                    continue
                try:
                    fit = fit_linear_tracklet(
                        mjds[inliers], ra[inliers], dec[inliers], sigma[inliers],
                        ra0_deg=ra0, dec0_deg=dec0,
                    )
                except ValueError:
                    continue
                fit_speed = fit.speed_arcsec_per_day / ARCSEC_PER_DEG
                if not (min_speed_deg_per_day <= fit_speed <= max_speed_deg_per_day):
                    continue
                if fit.residual_rms_arcsec > max_residual_rms_arcsec:
                    continue
                if fit.chi2 / fit.dof > chi2_dof_max:
                    continue
                if best_candidate is None or fit.chi2 < best_candidate[1].chi2:
                    best_candidate = (inliers, fit)
            if best_candidate is None:
                continue
            inliers, fit = best_candidate
            for k in inliers:
                used.add(k)
                used_mask[k] = True
            tid = f"TRK-{len(tracklets) + 1:04d}"
            tracklets.append(
                TrackletCandidate(
                    tracklet_id=tid,
                    detection_indices=inliers,
                    obsids=[detections[k]["obsid"] for k in inliers],
                    mjds=mjds[inliers].tolist(),
                    ra_deg=ra[inliers].tolist(),
                    dec_deg=dec[inliers].tolist(),
                    sigma_arcsec=sigma[inliers].tolist(),
                    fit=fit,
                )
            )
    LOGGER.info("Found %d linear tracklet candidates from %d detections", len(tracklets), len(detections))
    return tracklets
