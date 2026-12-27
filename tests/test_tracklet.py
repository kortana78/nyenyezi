"""Unit tests for RANSAC tracklet association on synthetic detection sets."""

import numpy as np

from astra.tracking.astrometry import tangent_to_sky
from astra.tracking.tracklet import find_tracklets, ransac_linear_tracklet


def _make_synthetic_field(seed=42, n_stars=250, n_epochs=3):
    rng = np.random.default_rng(seed)
    ra0, dec0 = 255.9302, 11.8654
    mjds = np.array([58200.0, 58200.04, 58200.08])
    stars_x = rng.uniform(-450, 450, n_stars)
    stars_y = rng.uniform(-450, 450, n_stars)
    detections = []
    for k, mjd in enumerate(mjds):
        # Static background stars (tiny measurement jitter).
        x = stars_x + rng.normal(0, 0.1, n_stars)
        y = stars_y + rng.normal(0, 0.1, n_stars)
        ra, dec = tangent_to_sky(x, y, ra0, dec0)
        for r, d in zip(ra, dec):
            detections.append({
                "obsid": f"exp{k}", "mid_exposure_mjd": float(mjd),
                "ra": float(r), "dec": float(d), "astrometric_sigma_arcsec": 0.2,
            })
    return detections, ra0, dec0, mjds


def test_constrained_ransac_recovers_injected_mover():
    detections, ra0, dec0, mjds = _make_synthetic_field()
    # Inject a main-belt-like mover: 30 arcsec/hour = 720 arcsec/day.
    vx, vy = 500.0, -517.0  # arcsec/day, ~30 arcsec/hour
    x0, y0 = -120.0, 80.0
    for k, mjd in enumerate(mjds):
        x = x0 + vx * (mjd - mjds[0])
        y = y0 + vy * (mjd - mjds[0])
        ra, dec = tangent_to_sky(x, y, ra0, dec0)
        detections.append({
            "obsid": f"exp{k}", "mid_exposure_mjd": float(mjd),
            "ra": float(ra), "dec": float(dec), "astrometric_sigma_arcsec": 0.2,
        })
    tracklets = find_tracklets(
        detections, min_observations=3, min_speed_deg_per_day=0.02,
        max_speed_deg_per_day=1.0, tolerance_arcsec=1.5,
    )
    movers = [t for t in tracklets if 600 <= t.fit.speed_arcsec_per_day <= 850]
    assert len(movers) >= 1, "Injected moving object not recovered"
    best = max(movers, key=lambda t: len(t.mjds))
    assert best.fit.residual_rms_arcsec < 0.5
    assert np.isclose(best.fit.dxi_dt, vx, atol=20)
    assert np.isclose(best.fit.deta_dt, vy, atol=20)


def test_uniform_ransac_recovers_noiseless_line():
    mjds = np.array([0.0, 0.02, 0.04, 0.06])
    xi = 10.0 + 300.0 * mjds
    eta = -5.0 + 120.0 * mjds
    sigma = np.full(len(mjds), 0.2)
    inliers, fit = ransac_linear_tracklet(
        mjds, xi, eta, sigma, tolerance_arcsec=1.0, n_iterations=500, rng=np.random.default_rng(0)
    )
    assert len(inliers) == 4
    assert fit is not None
    assert np.isclose(fit.dxi_dt, 300.0, atol=1e-6)
    assert np.isclose(fit.deta_dt, 120.0, atol=1e-6)
