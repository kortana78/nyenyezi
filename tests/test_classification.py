"""Unit tests for the leakage-safe Random Forest baseline.

Synthetic feature/label arrays are used to verify splitting, metrics and
feature-importance reporting only.
"""

import numpy as np
import pandas as pd
import pytest

from astra.classification.random_forest import (
    FEATURE_NAMES,
    extract_tracklet_features,
    train_baseline_random_forest,
)


def test_random_forest_group_split_and_metrics():
    rng = np.random.default_rng(7)
    n = 120
    groups = np.repeat(np.arange(12), 10)  # 12 exposures, 10 rows each
    y = rng.integers(0, 2, n)
    X_dict = {name: rng.normal(0, 1, n) for name in FEATURE_NAMES}
    # Make the label partially predictable from a single feature.
    X_dict["residual_rms_arcsec"] += 1.5 * y
    df = pd.DataFrame(X_dict)
    ev = train_baseline_random_forest(
        df, y, groups, test_size=0.3, n_estimators=50, max_depth=5, seed=0
    )
    assert ev.n_train + ev.n_test == n
    assert ev.precision >= 0.5
    assert ev.roc_auc is not None and ev.roc_auc >= 0.5
    assert len(ev.feature_importances) == len(FEATURE_NAMES)
    assert sum(ev.feature_importances.values()) == pytest.approx(1.0, abs=1e-6)


def test_random_forest_rejects_single_class():
    df = pd.DataFrame({name: np.zeros(20) for name in FEATURE_NAMES})
    with pytest.raises(ValueError):
        train_baseline_random_forest(df, np.zeros(20, dtype=int), np.arange(20))
