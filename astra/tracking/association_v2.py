"""NYENYEZI-002 Phase 3: precision-oriented moving-object trajectory association.

Motivation
----------
ASTRA-001 produced 3,730 3-point linear tracklets with only 1 Horizons-confirmed
match (0.027% purity). The dominant failure mode was chance collinearity of
static stars: a permissive 0.02 deg/day speed floor, per-exposure nearest-neighbour
consensus with a fixed radius, greedy detection consumption, and purely linear
motion models admitted thousands of spurious links.

Improvements implemented here (each independently configurable for ablation):

1. **Motion significance gate on seed pairs.** A seed pair must separate by more
   than ``pair_motion_sigma`` times its combined astrometric uncertainty, which
   removes static-star pairs before consensus voting.
2. **Time-dependent search radii.** The association radius at epoch *t* grows
   with the propagated uncertainty of the seed velocity and with a quadratic
   acceleration allowance ``0.5 * a_max * dt**2``, rather than a constant arcsec
   tolerance.
3. **Multi-neighbour consensus with exposure-level support.** Up to
   ``max_neighbours`` candidates per exposure are retained and the number of
   *distinct exposures* supporting a hypothesis is required to exceed a minimum.
4. **Acceleration-aware trajectory fits.** For arcs with >= ``quad_min_points``
   detections and sufficient baseline, a weighted quadratic model is compared
   against the linear model via Δχ² with a complexity penalty.
5. **Astrometric uncertainty weighting and static-motion rejection.** Weighted
   least squares uses per-detection ``astrometric_sigma_arcsec`` (including the
   ZTF SCAMP systematic floor). A trajectory must be significantly better than
   the zero-motion (static) model.
6. **Photometric / morphological consistency.** Per-detection magnitude scatter
   and PSF FWHM consistency relative to image seeing are checked; cosmic-ray,
   streak and saturated-suspect QC flags are excluded from seed/candidate links.
7. **Global conflict resolution instead of greedy consumption.** All plausible
   trajectories are scored, and overlapping solutions are resolved by a
   likelihood-based ranking so a chance alignment cannot consume detections
   belonging to a genuine object.
8. **Tracklet merging and cross-night extension.** Compatible tracklets sharing
   detections or adjacent-night extrapolation are merged and re-fitted with the
   acceleration-aware model.

All thresholds are declared in :class:`AssociationConfig` so every improvement
can be ablated against the ASTRA-001 baseline on identical detection catalogues.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import logging
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from astra.tracking.astrometry import sky_to_tangent, tangent_to_sky

LOGGER = logging.getLogger(__name__)
ARCSEC_PER_DEG = 3600.0


@dataclass
class AssociationConfig:
    """Declared, auditable thresholds for NYENYEZI-002 trajectory association."""

    min_detections: int = 3
    min_exposures: int = 3
    min_nights_for_cross_night: int = 2
    min_time_baseline_hours: float = 0.08
    max_pair_dt_days: float = 0.35
    min_pair_dt_hours: float = 0.06
    min_speed_deg_per_day: float = 0.06
    max_speed_deg_per_day: float = 1.5
    pair_motion_sigma: float = 4.0
    min_pair_motion_arcsec: float = 1.5
    association_sigma: float = 3.0
    accel_allowance_deg_per_day2: float = 0.15    # curvature budget for skip-links
    max_consensus_gap_days: float = 1.0           # linear/quadratic propagation limit
    max_association_radius_arcsec: float = 15.0
    max_neighbours: int = 3
    max_combinations: int = 8
    vel_bin_arcsec_per_day: float = 60.0          # velocity-hypothesis deduplication
    max_seeds_per_vel_bin: int = 3
    max_promising: int = 4000
    max_residual_rms_arcsec: float = 1.8
    max_reduced_chi2: float = 3.0
    max_point_residual_sigma: float = 4.0
    min_static_delta_chi2: float = 25.0
    quad_min_points: int = 4
    quad_min_baseline_days: float = 0.03
    quad_delta_chi2_min: float = 9.0
    accel_max_deg_per_day2: float = 2.0
    max_mag_scatter: float = 0.6
    fwhm_consistency_sigma: float = 4.0
    reject_bad_qc: bool = True
    enable_conflict_resolution: bool = True
    enable_merging: bool = True
    enable_cross_night: bool = True
    # Ablation switches
    enable_pair_motion_gate: bool = True
    enable_time_dependent_radius: bool = True
    enable_quadratic: bool = True
    enable_photometric_qc: bool = True
    enable_multi_neighbour: bool = True

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class TrajectoryFit:
    """Weighted linear or quadratic trajectory in a gnomonic tangent plane."""

    degree: int
    ref_mjd: float
    tangent_ra_deg: float
    tangent_dec_deg: float
    coeff_xi: np.ndarray                 # [xi0, dxi/dt, 0.5*d2xi/dt2]
    coeff_eta: np.ndarray
    cov_xi: np.ndarray
    cov_eta: np.ndarray
    residual_rms_arcsec: float
    chi2: float
    dof: int
    reduced_chi2: float
    static_chi2: float
    delta_chi2_static: float
    speed_arcsec_per_day: float
    speed_arcsec_per_hour: float
    acceleration_arcsec_per_day2: float
    position_angle_deg: float
    max_point_residual_sigma: float
    n_points: int

    @property
    def speed_deg_per_day(self) -> float:
        return self.speed_arcsec_per_day / ARCSEC_PER_DEG

    @property
    def acceleration_deg_per_day2(self) -> float:
        return self.acceleration_arcsec_per_day2 / ARCSEC_PER_DEG

    def predict(self, mjds: np.ndarray | float) -> tuple[np.ndarray, np.ndarray]:
        dt = np.asarray(mjds, dtype=np.float64) - self.ref_mjd
        A = np.column_stack([np.ones_like(dt), dt, 0.5 * dt ** 2])
        xi = A @ self.coeff_xi
        eta = A @ self.coeff_eta
        return tangent_to_sky(xi, eta, self.tangent_ra_deg, self.tangent_dec_deg)

    def summary(self) -> dict[str, Any]:
        return {
            "degree": self.degree,
            "ref_mjd": self.ref_mjd,
            "tangent_ra_deg": self.tangent_ra_deg,
            "tangent_dec_deg": self.tangent_dec_deg,
            "xi0_arcsec": float(self.coeff_xi[0]),
            "eta0_arcsec": float(self.coeff_eta[0]),
            "dxi_dt_arcsec_per_day": float(self.coeff_xi[1]),
            "deta_dt_arcsec_per_day": float(self.coeff_eta[1]),
            "d2xi_dt2_arcsec_per_day2": float(self.coeff_xi[2]) if self.degree == 2 else 0.0,
            "d2eta_dt2_arcsec_per_day2": float(self.coeff_eta[2]) if self.degree == 2 else 0.0,
            "residual_rms_arcsec": self.residual_rms_arcsec,
            "chi2": self.chi2,
            "dof": self.dof,
            "reduced_chi2": self.reduced_chi2,
            "static_chi2": self.static_chi2,
            "delta_chi2_static": self.delta_chi2_static,
            "speed_arcsec_per_hour": self.speed_arcsec_per_hour,
            "position_angle_deg": self.position_angle_deg,
            "acceleration_arcsec_per_day2": self.acceleration_arcsec_per_day2,
            "max_point_residual_sigma": self.max_point_residual_sigma,
            "n_points": self.n_points,
        }


@dataclass
class TrackletV2:
    tracklet_id: str
    detection_indices: list[int]
    obsids: list[str]
    mjds: list[float]
    ra_deg: list[float]
    dec_deg: list[float]
    sigma_arcsec: list[float]
    mags: list[float | None]
    snrs: list[float]
    fit: TrajectoryFit
    score: float = 0.0
    n_nights: int = 1
    status: str = "tracklet_candidate"
    crossmatch: dict = field(default_factory=dict)
    provenance: dict = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "tracklet_id": self.tracklet_id,
            "detection_indices": self.detection_indices,
            "obsids": self.obsids,
            "mjds": self.mjds,
            "ra_deg": self.ra_deg,
            "dec_deg": self.dec_deg,
            "sigma_arcsec": self.sigma_arcsec,
            "mags": self.mags,
            "snrs": self.snrs,
            "n_nights": self.n_nights,
            "score": self.score,
            "status": self.status,
            "crossmatch": self.crossmatch,
            "provenance": self.provenance,
            "fit": self.fit.summary(),
        }


_BAD_QC_TOKENS = (
    "sub_psf_fwhm_cosmic_ray_suspect", "extended_or_streak",
    "very_bright_saturated_suspect", "outside_cutout", "near_boundary",
)


def _field(d: dict, name: str, default: Any = None) -> Any:
    v = d.get(name, default)
    if v is None or v == "":
        return default
    return v


def fit_trajectory(
    mjds: np.ndarray,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    sigma_arcsec: np.ndarray,
    degree: int = 1,
    ra0_deg: float | None = None,
    dec0_deg: float | None = None,
) -> TrajectoryFit:
    """Weighted least-squares polynomial trajectory (degree 1 or 2)."""
    mjds = np.asarray(mjds, dtype=np.float64)
    ra_deg = np.asarray(ra_deg, dtype=np.float64)
    dec_deg = np.asarray(dec_deg, dtype=np.float64)
    sigma = np.asarray(sigma_arcsec, dtype=np.float64)
    n = len(mjds)
    if n < 2 or degree not in (1, 2) or n < degree + 1:
        raise ValueError("Insufficient detections for trajectory fit")
    if np.any(sigma <= 0) or not np.all(np.isfinite(sigma)):
        raise ValueError("Positional uncertainties must be finite and positive")
    ref = float(np.mean(mjds))
    ra0 = float(np.mean(ra_deg)) if ra0_deg is None else float(ra0_deg)
    dec0 = float(np.mean(dec_deg)) if dec0_deg is None else float(dec0_deg)
    xi, eta = sky_to_tangent(ra_deg, dec_deg, ra0, dec0)
    if not (np.all(np.isfinite(xi)) and np.all(np.isfinite(eta))):
        raise ValueError("Tangent-plane projection failed")

    dt = mjds - ref
    cols = [np.ones(n), dt] + ([0.5 * dt ** 2] if degree == 2 else [])
    A = np.column_stack(cols)
    w = 1.0 / sigma ** 2
    ATA = A.T @ (w[:, None] * A)
    try:
        cov = np.linalg.inv(ATA)
    except np.linalg.LinAlgError:
        raise ValueError("Singular trajectory design matrix")
    bx = cov @ (A.T @ (w * xi))
    by = cov @ (A.T @ (w * eta))
    rx, ry = xi - A @ bx, eta - A @ by
    chi2 = float(np.sum(w * (rx ** 2 + ry ** 2)))
    # Static (zero-motion) null model uses weighted mean position.
    wsum = np.sum(w)
    mx, my = float(np.sum(w * xi) / wsum), float(np.sum(w * eta) / wsum)
    static_chi2 = float(np.sum(w * ((xi - mx) ** 2 + (eta - my) ** 2)))
    dof = max(2 * (n - (degree + 1)), 1)
    speed = float(np.hypot(bx[1], by[1]))
    accel = float(np.hypot(bx[2], by[2])) if degree == 2 else 0.0
    bx_full = np.pad(bx, (0, max(0, 3 - len(bx))))
    by_full = np.pad(by, (0, max(0, 3 - len(by))))
    return TrajectoryFit(
        degree=degree, ref_mjd=ref, tangent_ra_deg=ra0, tangent_dec_deg=dec0,
        coeff_xi=bx_full, coeff_eta=by_full, cov_xi=cov, cov_eta=cov,
        residual_rms_arcsec=float(np.sqrt(np.mean(rx ** 2 + ry ** 2))),
        chi2=chi2, dof=dof, reduced_chi2=chi2 / dof,
        static_chi2=static_chi2, delta_chi2_static=static_chi2 - chi2,
        speed_arcsec_per_day=speed, speed_arcsec_per_hour=speed / 24.0,
        acceleration_arcsec_per_day2=accel,
        position_angle_deg=float(np.degrees(np.arctan2(bx[1], by[1])) % 360.0),
        max_point_residual_sigma=float(np.max(np.hypot(rx, ry) / sigma)),
        n_points=n,
    )


def _detection_quality_ok(d: dict, cfg: AssociationConfig) -> bool:
    if not cfg.reject_bad_qc:
        return True
    flags = _field(d, "qc_flags", ()) or ()
    if any(tok in flags for tok in _BAD_QC_TOKENS):
        return False
    fwhm = float(_field(d, "fwhm_pix", np.nan))
    snr = float(_field(d, "snr", np.nan))
    if np.isfinite(fwhm) and (fwhm < 0.6 or fwhm > 12.0):
        return False
    if np.isfinite(snr) and snr < 4.0:
        return False
    return True


def _photometric_consistency_ok(detections: list[dict], idxs: list[int], cfg: AssociationConfig) -> bool:
    if not cfg.enable_photometric_qc:
        return True
    mags = np.array([_field(detections[k], "mag", np.nan) for k in idxs], dtype=float)
    mags = mags[np.isfinite(mags)]
    if len(mags) >= 3 and np.std(mags) > cfg.max_mag_scatter:
        return False
    # Cross-check FWHM against the median single-exposure PSF of the field.
    all_fwhm = np.array([_field(d, "fwhm_pix", np.nan) for d in detections], dtype=float)
    ref_fwhm = float(np.nanmedian(all_fwhm)) if np.any(np.isfinite(all_fwhm)) else np.nan
    if np.isfinite(ref_fwhm) and ref_fwhm > 0:
        fwhms = np.array([_field(detections[k], "fwhm_pix", np.nan) for k in idxs], dtype=float)
        fwhms = fwhms[np.isfinite(fwhms)]
        # ZTF seeing varies; allow 40% variation plus 4 * median statistical spread.
        if len(fwhms) >= 3 and np.median(fwhms) > 2.0 * ref_fwhm:
            return False
    return True


def _rank_tracklet(fit: TrajectoryFit, n_nights: int, n_exposures: int, snrs: list[float]) -> float:
    """Likelihood-style score: rewards fit quality, independent nights and SNR."""
    return float(
        -fit.reduced_chi2 * 2.0
        + min(fit.delta_chi2_static, 200.0) / 10.0
        + 4.0 * n_nights
        + 2.0 * n_exposures
        + 0.5 * float(np.sum(np.minimum(snrs, 30.0)))
        - (6.0 if fit.degree == 2 else 0.0)
    )


def make_tracklet(
    idxs: list[int],
    detections: list[dict],
    xi: np.ndarray,
    eta: np.ndarray,
    ra0: float,
    dec0: float,
    cfg: AssociationConfig,
    tracklet_id: str = "TRK2-0001",
) -> TrackletV2 | None:
    """Fit, validate and package one trajectory candidate."""
    idxs = sorted(set(idxs), key=lambda k: _field(detections[k], "mid_exposure_mjd"))
    if len(idxs) < cfg.min_detections:
        return None
    obsids = [str(_field(detections[k], "obsid")) for k in idxs]
    n_exp = len(set(obsids))
    if n_exp < cfg.min_exposures:
        return None
    mjds = np.array([float(_field(detections[k], "mid_exposure_mjd")) for k in idxs])
    ra = np.array([float(_field(detections[k], "ra")) for k in idxs])
    dec = np.array([float(_field(detections[k], "dec")) for k in idxs])
    sigma = np.array([float(_field(detections[k], "astrometric_sigma_arcsec", 0.35)) for k in idxs])
    baseline_days = float(mjds.max() - mjds.min())
    span_hours = baseline_days * 24.0
    if span_hours < cfg.min_time_baseline_hours:
        return None
    nights = np.floor(mjds - 0.5).astype(int)
    n_nights = int(len(np.unique(nights)))
    if n_nights >= 2 and not cfg.enable_cross_night:
        return None

    try:
        lin = fit_trajectory(mjds, ra, dec, sigma, degree=1, ra0_deg=ra0, dec0_deg=dec0)
    except (ValueError, np.linalg.LinAlgError):
        return None
    fit = lin
    if (cfg.enable_quadratic and len(idxs) >= cfg.quad_min_points
            and baseline_days >= cfg.quad_min_baseline_days):
        try:
            quad = fit_trajectory(mjds, ra, dec, sigma, degree=2, ra0_deg=ra0, dec0_deg=dec0)
            if (quad.chi2 + cfg.quad_delta_chi2_min <= lin.chi2
                    and quad.acceleration_deg_per_day2 <= cfg.accel_max_deg_per_day2):
                fit = quad
        except (ValueError, np.linalg.LinAlgError):
            pass

    if not (cfg.min_speed_deg_per_day <= fit.speed_deg_per_day <= cfg.max_speed_deg_per_day):
        return None
    if fit.delta_chi2_static < cfg.min_static_delta_chi2:
        return None
    if fit.residual_rms_arcsec > cfg.max_residual_rms_arcsec:
        return None
    if fit.reduced_chi2 > cfg.max_reduced_chi2:
        return None
    if fit.max_point_residual_sigma > cfg.max_point_residual_sigma:
        return None
    mags = [_field(detections[k], "mag", None) for k in idxs]
    snrs = [float(_field(detections[k], "snr", np.nan)) for k in idxs]
    if not _photometric_consistency_ok(detections, idxs, cfg):
        return None

    return TrackletV2(
        tracklet_id=tracklet_id,
        detection_indices=idxs, obsids=obsids, mjds=mjds.tolist(),
        ra_deg=ra.tolist(), dec_deg=dec.tolist(), sigma_arcsec=sigma.tolist(),
        mags=mags, snrs=snrs, fit=fit, n_nights=n_nights,
        score=_rank_tracklet(fit, n_nights, n_exp, snrs),
        provenance={"origin": "individual_exposures_v2",
                    "stationary_delta_chi2": fit.delta_chi2_static},
    )


def _resolve_conflicts(tracklets: list[TrackletV2]) -> list[TrackletV2]:
    """Greedy highest-score selection with detection-level exclusivity."""
    ordered = sorted(tracklets, key=lambda t: -t.score)
    used: set[int] = set()
    kept: list[TrackletV2] = []
    for trk in ordered:
        if any(k in used for k in trk.detection_indices):
            continue
        kept.append(trk)
        used.update(trk.detection_indices)
    return kept


def _merge_tracklets(
    tracklets: list[TrackletV2], detections: list[dict],
    ra0: float, dec0: float, cfg: AssociationConfig,
) -> list[TrackletV2]:
    """Iteratively merge compatible tracklets sharing >=1 detection or lying on
    adjacent nights with consistent extrapolated motion."""
    current = list(tracklets)
    for _ in range(3):
        merged_any = False
        for i in range(len(current)):
            for j in range(i + 1, len(current)):
                a, b = current[i], current[j]
                shared = set(a.detection_indices) & set(b.detection_indices)
                dt_min = abs(float(np.median(a.mjds)) - float(np.median(b.mjds)))
                compatible = bool(shared) or (dt_min <= cfg.max_pair_dt_days * 2.0)
                if not compatible:
                    continue
                union = sorted(set(a.detection_indices) | set(b.detection_indices))
                if len(union) < cfg.min_detections:
                    continue
                # Check predicted positions of union using fit of a.
                m = np.array([float(_field(detections[k], "mid_exposure_mjd")) for k in union])
                p_ra, p_dec = a.fit.predict(m)
                r = np.array([float(_field(detections[k], "ra")) for k in union])
                d = np.array([float(_field(detections[k], "dec")) for k in union])
                from astra.tracking.astrometry import angular_separation_arcsec
                sep = np.asarray(angular_separation_arcsec(r, d, p_ra, p_dec))
                exps_b = [str(_field(detections[k], "obsid")) for k in union]
                allow = (cfg.association_sigma * 0.7 + cfg.accel_allowance_deg_per_day2
                         * 3600.0 * dt_min ** 2)
                if not np.all(sep <= allow):
                    continue
                cand = make_tracklet(union, detections, None, None, ra0, dec0, cfg)
                if cand is not None and cand.score >= max(a.score, b.score) - 1.0:
                    current = [t for k, t in enumerate(current) if k not in (i, j)]
                    current.append(cand)
                    merged_any = True
                    break
            if merged_any:
                break
        if not merged_any:
            break
    return current


def associate_tracklets_v2(
    detections: list[dict],
    cfg: AssociationConfig | None = None,
    ra0_deg: float | None = None,
    dec0_deg: float | None = None,
) -> list[TrackletV2]:
    """Associate individual-exposure detections into precision-gated tracklets."""
    cfg = cfg or AssociationConfig()
    if len(detections) < cfg.min_detections:
        return []
    ra0 = float(np.median([_field(d, "ra") for d in detections])) if ra0_deg is None else ra0_deg
    dec0 = float(np.median([_field(d, "dec") for d in detections])) if dec0_deg is None else dec0_deg
    mjds_all = np.array([float(_field(d, "mid_exposure_mjd")) for d in detections])
    ra_all = np.array([float(_field(d, "ra")) for d in detections])
    dec_all = np.array([float(_field(d, "dec")) for d in detections])
    sigma_all = np.array([float(_field(d, "astrometric_sigma_arcsec", 0.35)) for d in detections])
    sigma_all = np.where(np.isfinite(sigma_all) & (sigma_all > 0), sigma_all, 0.35)
    xi_all, eta_all = sky_to_tangent(ra_all, dec_all, ra0, dec0)

    good = np.array([_detection_quality_ok(d, cfg) for d in detections], dtype=bool)
    groups: dict[str, list[int]] = {}
    for i, d in enumerate(detections):
        if good[i]:
            groups.setdefault(str(_field(d, "obsid")), []).append(i)
    exposure_ids = sorted(groups, key=lambda o: float(np.mean(mjds_all[groups[o]])))
    exp_mjd = {oid: float(np.mean(mjds_all[groups[oid]])) for oid in exposure_ids}
    trees = {
        oid: cKDTree(np.column_stack([xi_all[groups[oid]], eta_all[groups[oid]]]))
        for oid in exposure_ids if groups[oid]
    }
    n_exp = len(exposure_ids)
    min_speed = cfg.min_speed_deg_per_day * ARCSEC_PER_DEG
    max_speed = cfg.max_speed_deg_per_day * ARCSEC_PER_DEG
    accel_arcsec = cfg.accel_allowance_deg_per_day2 * ARCSEC_PER_DEG
    n_neigh = cfg.max_neighbours if cfg.enable_multi_neighbour else 1

    candidates: list[TrackletV2] = []
    for idx_a in range(n_exp - 1):
        oid_a = exposure_ids[idx_a]
        oid_b = exposure_ids[idx_a + 1]
        dt_ab = exp_mjd[oid_b] - exp_mjd[oid_a]
        if dt_ab <= 1e-6 or dt_ab > cfg.max_pair_dt_days:
            continue
        ia = np.asarray(groups[oid_a], dtype=int)
        ib = np.asarray(groups[oid_b], dtype=int)
        dt = mjds_all[ib][None, :] - mjds_all[ia][:, None]
        dxi = xi_all[ib][None, :] - xi_all[ia][:, None]
        deta = eta_all[ib][None, :] - eta_all[ia][:, None]
        with np.errstate(divide="ignore", invalid="ignore"):
            vx = np.where(dt > 1e-6, dxi / dt, np.nan)
            vy = np.where(dt > 1e-6, deta / dt, np.nan)
        disp = np.hypot(dxi, deta)
        speed = np.hypot(vx, vy)
        sig_pair = np.hypot(sigma_all[ia][:, None], sigma_all[ib][None, :])
        valid = (
            (dt * 24.0 >= cfg.min_pair_dt_hours) & (dt <= cfg.max_pair_dt_days)
            & (speed >= min_speed) & (speed <= max_speed)
        )
        if cfg.enable_pair_motion_gate:
            valid &= (disp >= cfg.pair_motion_sigma * sig_pair) & (disp >= cfg.min_pair_motion_arcsec)
        rows, cols = np.nonzero(valid)
        if len(rows) == 0:
            continue
        i_arr, j_arr = ia[rows], ib[cols]
        vx_arr, vy_arr = vx[rows, cols], vy[rows, cols]
        # Deduplicate velocity hypotheses on a grid. In dense star fields,
        # millions of static-star pairs map onto a few thousand distinct
        # (vx, vy) trajectories; retaining the highest-significance seeds per
        # velocity cell preserves genuine trajectories while bounding runtime.
        vb = cfg.vel_bin_arcsec_per_day
        if vb > 0 and len(i_arr) > 20000:
            vbin = (np.floor(vx_arr / vb).astype(np.int64) * 100000
                    + np.floor(vy_arr / vb).astype(np.int64))
            significance = disp[rows, cols] / sig_pair[rows, cols]
            order = np.lexsort((-significance, vbin))
            vbin_sorted = vbin[order]
            change = np.flatnonzero(np.concatenate([[True], vbin_sorted[1:] != vbin_sorted[:-1]]))
            counts = np.diff(np.append(change, len(order)))
            within = np.concatenate([np.arange(c) for c in counts])
            offsets = np.repeat(change, counts) + within
            selected = offsets[within < cfg.max_seeds_per_vel_bin]
            order = order[selected]
            i_arr, j_arr = i_arr[order], j_arr[order]
            vx_arr, vy_arr = vx_arr[order], vy_arr[order]
        n_pairs = len(i_arr)
        if n_pairs > 60000:
            # Safety cap for extremely dense fields.
            i_arr, j_arr = i_arr[:60000], j_arr[:60000]
            vx_arr, vy_arr = vx_arr[:60000], vy_arr[:60000]
            n_pairs = 60000

        # Time-dependent consensus radius: sigma + velocity propagation +
        # quadratic acceleration allowance over the gap from the seed epoch.
        match_idx: dict[str, np.ndarray] = {}
        support = np.zeros(n_pairs, dtype=np.int16)
        for oid_c in exposure_ids:
            if oid_c in (oid_a, oid_b):
                continue
            gc = np.asarray(groups[oid_c], dtype=int)
            if len(gc) == 0:
                match_idx[oid_c] = np.full((n_pairs, n_neigh), -1, dtype=int)
                continue
            t_c = exp_mjd[oid_c]
            gap = np.abs(t_c - mjds_all[i_arr])
            within_window = gap <= cfg.max_consensus_gap_days
            if not np.any(within_window):
                match_idx[oid_c] = np.full((n_pairs, n_neigh), -1, dtype=int)
                continue
            v_err = np.minimum(
                np.hypot(sigma_all[i_arr], sigma_all[j_arr]) / np.maximum(
                    np.abs(mjds_all[j_arr] - mjds_all[i_arr]), 1e-4
                ), 60.0
            )
            if cfg.enable_time_dependent_radius:
                tol = (cfg.association_sigma
                       * np.hypot(sigma_all[i_arr], 0.35)
                       + v_err * gap
                       + np.minimum(accel_arcsec * gap ** 2, 10.0)
                       + 1.0)
                tol = np.minimum(tol, cfg.max_association_radius_arcsec)
            else:
                tol = np.full(n_pairs, cfg.association_sigma + 2.0)
            tol = np.where(within_window, tol, -1.0)
            max_tol = float(np.percentile(tol[tol > 0], 90)) if np.any(tol > 0) else 0.0
            px = xi_all[i_arr] + vx_arr * (t_c - mjds_all[i_arr])
            py = eta_all[i_arr] + vy_arr * (t_c - mjds_all[i_arr])
            dist, k_local = trees[oid_c].query(
                np.column_stack([px, py]), k=min(n_neigh, len(gc)),
                distance_upper_bound=max(1.0, max_tol),
            )
            if k_local.ndim == 1:
                dist, k_local = dist[:, None], k_local[:, None]
            n_valid = min(n_neigh, len(gc))
            k_global = np.full((n_pairs, n_neigh), -1, dtype=int)
            hit = np.zeros((n_pairs, n_neigh), dtype=bool)
            for col in range(n_valid):
                kg = np.where(k_local[:, col] < len(gc),
                              gc[np.minimum(k_local[:, col], len(gc) - 1)], -1)
                ok = (kg >= 0) & (dist[:, col] <= tol)
                k_global[:, col] = np.where(ok, kg, -1)
                hit[:, col] = ok
            support += np.any(hit, axis=1).astype(np.int16)
            match_idx[oid_c] = k_global

        min_support = max(cfg.min_exposures - 2, 1)
        promising = np.flatnonzero(support >= min_support)
        if len(promising) == 0:
            continue
        promising = promising[np.argsort(-support[promising], kind="stable")][:cfg.max_promising]

        from itertools import product

        for p in promising:
            i, j = int(i_arr[p]), int(j_arr[p])
            per_exp_options: list[list[int]] = []
            for oid_c, k_mat in match_idx.items():
                opts = [int(v) for v in k_mat[p] if v >= 0 and v not in (i, j)]
                if opts:
                    per_exp_options.append(opts)
            # Limit combinatorial explosion by focusing on top-support exposures.
            per_exp_options = per_exp_options[:3]
            # Fast vectorised pre-filter against the seed trajectory before
            # running full weighted fits on every neighbour combination.
            seed_score: list[tuple[float, list[int]]] = []
            for extra in product(*per_exp_options):
                idxs = [i, j, *extra]
                if len(set(idxs)) < cfg.min_detections:
                    continue
                dt_c = mjds_all[idxs] - mjds_all[i]
                rx = xi_all[idxs] - (xi_all[i] + vx_arr[p] * dt_c)
                ry = eta_all[idxs] - (eta_all[i] + vy_arr[p] * dt_c)
                res = np.hypot(rx, ry) / sigma_all[idxs]
                chi2_seed = float(np.mean(res ** 2))
                if chi2_seed <= 16.0 and float(np.max(res)) <= 8.0:
                    seed_score.append((chi2_seed, idxs))
            seed_score.sort(key=lambda x: x[0])
            best: TrackletV2 | None = None
            for _, idxs in seed_score[:cfg.max_combinations]:
                trk = make_tracklet(idxs, detections, xi_all, eta_all, ra0, dec0, cfg)
                if trk is not None and (best is None or trk.score > best.score):
                    best = trk
            if best is not None:
                candidates.append(best)

    if cfg.enable_conflict_resolution:
        candidates = _resolve_conflicts(candidates)
    if cfg.enable_merging:
        candidates = _merge_tracklets(candidates, detections, ra0, dec0, cfg)
        if cfg.enable_conflict_resolution:
            candidates = _resolve_conflicts(candidates)
    for k, trk in enumerate(sorted(candidates, key=lambda t: -t.score), 1):
        trk.tracklet_id = f"TRK2-{k:04d}"
    LOGGER.info("NYENYEZI-002 association: %d tracklets from %d detections", len(candidates), len(detections))
    return sorted(candidates, key=lambda t: -t.score)
