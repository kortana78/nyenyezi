"""Scientific validation metrics with explicit uncertainty estimates."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
import pandas as pd


@dataclass
class DetectionMetrics:
    n_exposures: int
    n_detections: int
    n_tracklets: int
    n_known_objects_prefilter: int
    n_known_objects_in_fov: int
    n_known_objects_recovered: int
    completeness_prefilter: float
    completeness_in_fov: float
    n_tracklets_matched_known: int
    tracklet_purity: float
    mean_astrometric_residual_arcsec: float
    median_astrometric_residual_arcsec: float
    rms_astrometric_residual_arcsec: float
    p95_astrometric_residual_arcsec: float
    residual_ci95_arcsec: tuple[float, float]


def bootstrap_mean_ci(values: np.ndarray, n_boot: int = 2000, seed: int = 0) -> tuple[float, float]:
    """Percentile bootstrap 95% confidence interval for the mean."""
    vals = np.asarray(values, dtype=np.float64)
    vals = vals[np.isfinite(vals)]
    if len(vals) < 2:
        return (np.nan, np.nan)
    rng = np.random.default_rng(seed)
    samples = vals[rng.integers(0, len(vals), size=(n_boot, len(vals)))].mean(axis=1)
    return float(np.percentile(samples, 2.5)), float(np.percentile(samples, 97.5))


def compute_recovery_metrics(
    n_exposures: int,
    n_detections: int,
    recovery: pd.DataFrame,
    tracklets: list[dict],
    ra0_deg: float | None = None,
    dec0_deg: float | None = None,
    cutout_radius_deg: float | None = None,
    min_recovered_epochs: int = 2,
    min_in_fov_epochs: int = 2,
) -> DetectionMetrics:
    """Compute completeness, purity and astrometric residual statistics.

    Two completeness denominators are reported:

    * ``completeness_prefilter``: fraction of all coarse two-body prefilter
      objects recovered (mostly objects that never entered the small cutout).
    * ``completeness_in_fov``: fraction of objects whose Horizons-predicted
      position lay inside the cutout AND brighter than the per-epoch ZTF
      magnitude limit at >= ``min_in_fov_epochs`` epochs, that were recovered.
    """
    from astra.tracking.astrometry import angular_separation_arcsec

    n_prefilter = int(recovery["designation"].nunique())
    per_object = recovery.groupby("designation").agg(
        n_epochs=("matched", "size"),
        n_recovered=("matched", "sum"),
    )
    recovered_ids = per_object[per_object["n_recovered"] >= min_recovered_epochs].index
    n_recovered = int(len(recovered_ids))
    completeness_prefilter = n_recovered / n_prefilter if n_prefilter > 0 else np.nan

    if ra0_deg is not None and dec0_deg is not None and cutout_radius_deg is not None:
        sep = np.asarray(angular_separation_arcsec(
            recovery["pred_ra"].to_numpy(), recovery["pred_dec"].to_numpy(), ra0_deg, dec0_deg
        )) / 3600.0
        r = recovery.copy()
        r["in_cutout"] = sep <= cutout_radius_deg
        r["detectable_in_fov"] = r["in_cutout"] & (r["V_horizons"] <= r["maglimit"])
        in_fov = r.groupby("designation").agg(
            n_in_fov=("in_cutout", "sum"),
            n_detectable=("detectable_in_fov", "sum"),
            n_recovered=("matched", "sum"),
        )
        n_in_fov = int(((in_fov["n_in_fov"] >= min_in_fov_epochs) & (in_fov["n_detectable"] >= min_in_fov_epochs)).sum())
    else:
        n_in_fov = n_prefilter
    completeness_in_fov = n_recovered / n_in_fov if n_in_fov > 0 else np.nan

    n_trk = len(tracklets)
    n_matched_trk = sum(1 for t in tracklets if t.get("status") == "known_object_match")
    purity = n_matched_trk / n_trk if n_trk > 0 else np.nan
    residuals = recovery.loc[recovery["matched"], "sep_arcsec"].to_numpy(dtype=np.float64)
    residuals = residuals[np.isfinite(residuals)]
    return DetectionMetrics(
        n_exposures=n_exposures,
        n_detections=n_detections,
        n_tracklets=n_trk,
        n_known_objects_prefilter=n_prefilter,
        n_known_objects_in_fov=n_in_fov,
        n_known_objects_recovered=n_recovered,
        completeness_prefilter=float(completeness_prefilter),
        completeness_in_fov=float(completeness_in_fov),
        n_tracklets_matched_known=n_matched_trk,
        tracklet_purity=float(purity),
        mean_astrometric_residual_arcsec=float(np.mean(residuals)) if len(residuals) else np.nan,
        median_astrometric_residual_arcsec=float(np.median(residuals)) if len(residuals) else np.nan,
        rms_astrometric_residual_arcsec=float(np.sqrt(np.mean(residuals ** 2))) if len(residuals) else np.nan,
        p95_astrometric_residual_arcsec=float(np.percentile(residuals, 95)) if len(residuals) else np.nan,
        residual_ci95_arcsec=bootstrap_mean_ci(residuals),
    )
