"""Conventional Random Forest baseline for tracklet reliability scoring.

Scientific caveat
-----------------
This classifier scores *tracklet quality / known-object consistency*, not
discovery. Positive labels are tracklets confirmed against authoritative JPL
Horizons ephemerides; negative labels are tracklets with no corresponding
known object within the astrometric error budget. An unmatched tracklet is
not necessarily a new object: it may be an artefact, a chance star alignment,
or an uncatalogued moving object. No model output is ever used to establish
discovery status.

Leakage control
---------------
Train/test splits are grouped by exposure (or night) so that detections from
the same image never appear in both partitions.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    average_precision_score,
    confusion_matrix,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import GroupShuffleSplit

FEATURE_NAMES = (
    "angular_speed_arcsec_h",
    "position_angle_deg",
    "n_detections",
    "n_exposures",
    "time_baseline_hours",
    "residual_rms_arcsec",
    "reduced_chi2",
    "median_snr",
    "min_snr",
    "median_fwhm_pix",
    "median_astrometric_sigma_arcsec",
    "median_mag",
    "median_background",
    "median_background_rms",
    "n_qc_flagged",
)


def extract_tracklet_features(tracklets: list[Any], detections_by_index: dict[int, dict]) -> pd.DataFrame:
    """Build a fixed-length numerical feature table from tracklet records."""
    rows: list[dict[str, float]] = []
    for trk in tracklets:
        dets = [detections_by_index[i] for i in trk.detection_indices]
        snr = np.array([float(d["snr"]) for d in dets])
        fwhm = np.array([float(d["fwhm_pix"]) for d in dets])
        sig = np.array([float(d["astrometric_sigma_arcsec"]) for d in dets])
        mag = np.array([float(d["mag"]) for d in dets if np.isfinite(d.get("mag", np.nan))])
        bkg = np.array([float(d["local_background"]) for d in dets])
        bkg_rms = np.array([float(d["local_background_rms"]) for d in dets])
        n_qc = sum(1 for d in dets if d.get("qc_flags"))
        rows.append({
            "tracklet_id": trk.tracklet_id,
            "angular_speed_arcsec_h": float(trk.fit.speed_arcsec_per_hour),
            "position_angle_deg": float(trk.fit.position_angle_deg),
            "n_detections": len(dets),
            "n_exposures": len(set(trk.obsids)),
            "time_baseline_hours": (trk.mjds[-1] - trk.mjds[0]) * 24.0,
            "residual_rms_arcsec": float(trk.fit.residual_rms_arcsec),
            "reduced_chi2": float(trk.fit.chi2 / trk.fit.dof),
            "median_snr": float(np.nanmedian(snr)),
            "min_snr": float(np.nanmin(snr)),
            "median_fwhm_pix": float(np.nanmedian(fwhm)),
            "median_astrometric_sigma_arcsec": float(np.nanmedian(sig)),
            "median_mag": float(np.nanmedian(mag)) if len(mag) else np.nan,
            "median_background": float(np.nanmedian(bkg)),
            "median_background_rms": float(np.nanmedian(bkg_rms)),
            "n_qc_flagged": float(n_qc),
        })
    df = pd.DataFrame(rows)
    if "median_mag" in df.columns:
        df["median_mag"] = df["median_mag"].fillna(float(df["median_mag"].median()))
    return df


@dataclass
class RFEvaluation:
    n_train: int
    n_test: int
    n_positives: int
    precision: float
    recall: float
    roc_auc: float | None
    pr_auc: float | None
    confusion_matrix: list[list[int]]
    feature_importances: dict[str, float]
    model: RandomForestClassifier


def train_baseline_random_forest(
    features: pd.DataFrame,
    labels: np.ndarray,
    groups: np.ndarray,
    test_size: float = 0.3,
    n_estimators: int = 200,
    max_depth: int = 8,
    min_samples_leaf: int = 3,
    seed: int = 0,
) -> RFEvaluation:
    """Train and evaluate a leakage-safe Random Forest baseline."""
    X = features[list(FEATURE_NAMES)].to_numpy(dtype=np.float64)
    y = np.asarray(labels, dtype=int)
    g = np.asarray(groups)
    if len(np.unique(y)) < 2:
        raise ValueError("Both positive and negative labelled examples are required")
    splitter = GroupShuffleSplit(n_splits=1, test_size=test_size, random_state=seed)
    train_idx, test_idx = next(splitter.split(X, y, g))
    if len(np.unique(y[train_idx])) < 2 or len(np.unique(y[test_idx])) < 2:
        raise ValueError("Group split did not preserve both classes in train and test")
    model = RandomForestClassifier(
        n_estimators=n_estimators,
        max_depth=max_depth,
        min_samples_leaf=min_samples_leaf,
        random_state=seed,
        n_jobs=-1,
    )
    model.fit(X[train_idx], y[train_idx])
    proba = model.predict_proba(X[test_idx])[:, 1]
    pred = (proba >= 0.5).astype(int)
    return RFEvaluation(
        n_train=int(len(train_idx)),
        n_test=int(len(test_idx)),
        n_positives=int(np.sum(y == 1)),
        precision=float(precision_score(y[test_idx], pred, zero_division=0)),
        recall=float(recall_score(y[test_idx], pred, zero_division=0)),
        roc_auc=float(roc_auc_score(y[test_idx], proba)) if len(np.unique(y[test_idx])) == 2 else None,
        pr_auc=float(average_precision_score(y[test_idx], proba)),
        confusion_matrix=confusion_matrix(y[test_idx], pred).tolist(),
        feature_importances={
            name: float(imp)
            for name, imp in zip(FEATURE_NAMES, model.feature_importances_)
        },
        model=model,
    )
