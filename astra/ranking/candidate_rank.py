"""NYENYEZI-002 Phase 5: hard scientific quality gates and transparent ranking.

Hard gates are evaluated *before* any numerical score; a candidate that fails a
gate is not promoted regardless of score. The score is an interpretable weighted
sum of measured quantities, never an AI confidence score, and can never override
contradictory astrometric, morphological or known-object evidence.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from astra.tracking.association_v2 import TrackletV2


@dataclass
class RankingConfig:
    """Quality gates and score weights (all explicit and auditable)."""

    min_detections: int = 3
    min_exposures: int = 3
    min_nights: int = 2
    max_reduced_chi2: float = 3.0
    max_residual_rms_arcsec: float = 1.8
    min_static_delta_chi2: float = 25.0
    min_snr: float = 5.0
    max_astrometric_sigma_arcsec: float = 0.9
    min_speed_deg_per_day: float = 0.06
    max_speed_deg_per_day: float = 1.5
    max_accel_deg_per_day2: float = 2.0
    require_diff_detections: int = 2
    require_clean_cnd: bool = True
    require_clean_horizons: bool = True
    # weights (sum = 1.0)
    w_nights: float = 0.22
    w_detections: float = 0.16
    w_astrometry: float = 0.14
    w_trajectory: float = 0.16
    w_snr: float = 0.10
    w_motion: float = 0.06
    w_morphology: float = 0.06
    w_known_elimination: float = 0.06
    w_orbit: float = 0.04

    def to_dict(self) -> dict[str, Any]:
        from dataclasses import asdict
        return asdict(self)


@dataclass
class RankedCandidate:
    candidate_id: str
    tracklet: TrackletV2
    gates_passed: bool
    failed_gates: list[str]
    score: float
    components: dict[str, float]
    flags: list[str] = field(default_factory=list)
    orbit_summary: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        d = self.tracklet.to_dict()
        d.update({
            "candidate_id": self.candidate_id,
            "gates_passed": self.gates_passed,
            "failed_gates": self.failed_gates,
            "rank_score": self.score,
            "score_components": self.components,
            "flags": self.flags,
            "orbit_summary": self.orbit_summary,
        })
        return d


def apply_quality_gates(
    trk: TrackletV2, cfg: RankingConfig,
    n_diff: int,
    n_cnd_matches: int,
    horizons_max_sep_arcsec: float,
    horizons_reduced_chi2: float,
) -> list[str]:
    """Return a list of failed hard gates (empty means all gates passed)."""
    fails: list[str] = []
    fit = trk.fit
    n_det = len(trk.detection_indices)
    if n_det < cfg.min_detections:
        fails.append(f"n_detections<{cfg.min_detections}")
    if len(set(trk.obsids)) < cfg.min_exposures:
        fails.append(f"n_exposures<{cfg.min_exposures}")
    if trk.n_nights < cfg.min_nights:
        fails.append(f"n_nights<{cfg.min_nights}")
    if fit.reduced_chi2 > cfg.max_reduced_chi2:
        fails.append("reduced_chi2_exceeds_gate")
    if fit.residual_rms_arcsec > cfg.max_residual_rms_arcsec:
        fails.append("residual_rms_exceeds_gate")
    if fit.delta_chi2_static < cfg.min_static_delta_chi2:
        fails.append("motion_not_significant")
    if not (cfg.min_speed_deg_per_day <= fit.speed_deg_per_day <= cfg.max_speed_deg_per_day):
        fails.append("speed_outside_physical_range")
    if fit.acceleration_deg_per_day2 > cfg.max_accel_deg_per_day2:
        fails.append("acceleration_unphysical")
    if trk.snrs and min(trk.snrs) < cfg.min_snr:
        fails.append("low_snr_detection")
    if trk.sigma_arcsec and np.nanmax(trk.sigma_arcsec) > cfg.max_astrometric_sigma_arcsec:
        fails.append("astrometric_uncertainty_too_large")
    if n_diff < cfg.require_diff_detections:
        fails.append("insufficient_difference_image_detections")
    if cfg.require_clean_cnd and n_cnd_matches > 0:
        fails.append("MPC_CND_near_duplicate_known_object")
    if cfg.require_clean_horizons and horizons_reduced_chi2 <= 4.0 and horizons_max_sep_arcsec <= 5.0:
        fails.append("JPL_Horizons_known_object_match")
    return fails


def compute_rank(
    trk: TrackletV2,
    cfg: RankingConfig,
    n_diff: int,
    horizons_min_sep_arcsec: float,
    orbit_ok: bool,
    morphology_ok: bool,
) -> tuple[float, dict[str, float]]:
    """Transparent weighted score in [0, 1] from measured astrometric quantities."""
    fit = trk.fit
    n_det = len(trk.detection_indices)
    n_exp = len(set(trk.obsids))
    c_nights = min(trk.n_nights / 4.0, 1.0)
    c_det = min(n_det / 6.0, 1.0) * 0.7 + min(n_exp / 6.0, 1.0) * 0.3
    median_sig = float(np.nanmedian(trk.sigma_arcsec)) if trk.sigma_arcsec else 1.0
    c_astrom = float(np.clip((1.0 - median_sig) / 0.7, 0.0, 1.0))
    c_traj = float(np.clip(1.0 - fit.reduced_chi2 / cfg.max_reduced_chi2, 0.0, 1.0))
    median_snr = float(np.nanmedian(trk.snrs)) if trk.snrs else 0.0
    c_snr = float(np.clip((median_snr - 5.0) / 20.0, 0.0, 1.0))
    # Main-belt-like angular speeds (~0.1-0.6 deg/day) score highest;
    # very slow or very fast motion is not penalised into invalidity.
    speed = fit.speed_deg_per_day
    c_motion = float(np.exp(-0.5 * ((np.log10(max(speed, 1e-3)) - np.log10(0.25)) / 0.6) ** 2))
    c_morph = float(morphology_ok) * min(n_diff / max(n_det, 1), 1.0)
    c_elim = float(np.clip(horizons_min_sep_arcsec / 30.0, 0.0, 1.0)) if np.isfinite(horizons_min_sep_arcsec) else 1.0
    c_orbit = float(orbit_ok)
    components = {
        "nights": c_nights, "detections": c_det, "astrometry": c_astrom,
        "trajectory": c_traj, "snr": c_snr, "motion": c_motion,
        "morphology": c_morph, "known_elimination": c_elim, "orbit": c_orbit,
    }
    score = sum(getattr(cfg, f"w_{k}") * v for k, v in components.items())
    return float(score), components


def morphology_check(trk: TrackletV2, detections: list[dict]) -> bool:
    """Check PSF width consistency and absence of streak/cosmic-ray QC flags."""
    fwhms = np.array([float(_f(detections[k], "fwhm_pix", np.nan)) for k in trk.detection_indices])
    fwhms = fwhms[np.isfinite(fwhms)]
    if len(fwhms) < 2:
        return False
    if np.max(fwhms) / max(np.min(fwhms), 0.5) > 2.5:
        return False
    for k in trk.detection_indices:
        flags = _f(detections[k], "qc_flags", ()) or ()
        if any(tok in flags for tok in ("extended_or_streak", "sub_psf_fwhm_cosmic_ray_suspect",
                                        "very_bright_saturated_suspect")):
            return False
    return True


def _f(d: dict, key: str, default: Any = None) -> Any:
    v = d.get(key, default)
    return default if v is None else v
