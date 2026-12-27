"""Unit tests for tangent-plane astrometry and linear trajectory fitting.

Synthetic test fixtures are used here solely to verify numerical correctness;
they are not astronomical observations.
"""

import numpy as np
import pytest

from astra.tracking.astrometry import (
    angular_separation_arcsec,
    fit_linear_tracklet,
    predict_position,
    sky_to_tangent,
    tangent_to_sky,
)


@pytest.mark.parametrize("ra0,dec0", [(0.0, 0.0), (255.9302, 11.8654), (123.4, -45.6), (359.9, 89.0)])
def test_tangent_plane_roundtrip(ra0, dec0):
    offsets = np.array([[-600.0, -300.0], [0.0, 0.0], [450.0, -120.0], [100.0, 700.0]])
    ra, dec = tangent_to_sky(offsets[:, 0], offsets[:, 1], ra0, dec0)
    xi, eta = sky_to_tangent(ra, dec, ra0, dec0)
    np.testing.assert_allclose(xi, offsets[:, 0], atol=1e-6)
    np.testing.assert_allclose(eta, offsets[:, 1], atol=1e-6)


def test_angular_separation_matches_spherical_geometry():
    # 1 degree along the equator.
    sep = angular_separation_arcsec(10.0, 0.0, 11.0, 0.0)
    assert np.isclose(sep, 3600.0, rtol=1e-10)
    # 1 degree great-circle separation along a meridian.
    sep2 = angular_separation_arcsec(10.0, 20.0, 10.0, 21.0)
    assert np.isclose(sep2, 3600.0, rtol=1e-10)
    assert angular_separation_arcsec(10.0, 20.0, 10.0, 20.0) == pytest.approx(0.0, abs=1e-9)


def test_linear_fit_recovers_known_motion():
    ra0, dec0 = 255.9302, 11.8654
    mjds = np.array([58200.0, 58200.05, 58200.10, 58200.15])
    # Known linear motion of 120 arcsec/day east, -40 arcsec/day north.
    xi = -100.0 + 120.0 * (mjds - 58200.0)
    eta = 50.0 - 40.0 * (mjds - 58200.0)
    ra, dec = tangent_to_sky(xi, eta, ra0, dec0)
    fit = fit_linear_tracklet(mjds, ra, dec, np.full(len(mjds), 0.2), ra0_deg=ra0, dec0_deg=dec0)
    assert fit.n_points == 4
    assert fit.residual_rms_arcsec < 1e-6
    assert fit.chi2 / fit.dof < 1e-10
    assert np.isclose(fit.dxi_dt, 120.0, atol=1e-5)
    assert np.isclose(fit.deta_dt, -40.0, atol=1e-5)
    assert np.isclose(fit.speed_arcsec_per_day, np.hypot(120.0, -40.0), atol=1e-5)
    # Predict back at a different epoch.
    p_ra, p_dec = predict_position(fit, 58200.20)
    x_p, y_p = sky_to_tangent(p_ra, p_dec, ra0, dec0)
    assert np.isclose(x_p, -100.0 + 120.0 * 0.20, atol=1e-5)
    assert np.isclose(y_p, 50.0 - 40.0 * 0.20, atol=1e-5)


def test_fit_rejects_invalid_uncertainties():
    with pytest.raises(ValueError):
        fit_linear_tracklet([1.0, 2.0], [10.0, 10.1], [20.0, 20.1], [0.0, 0.2])
