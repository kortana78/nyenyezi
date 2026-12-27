"""Unit tests for Keplerian two-body propagation.

These verify internal mathematical consistency; an external validation against
JPL Horizons is documented separately in ``docs/validation_report.md``.
"""

import numpy as np
import pytest

from astra.orbit.kepler import (
    GM_SUN,
    earth_heliocentric_ecliptic,
    elements_to_state,
    solve_kepler,
)


@pytest.mark.parametrize("e", [0.0, 0.05, 0.2, 0.5, 0.85])
def test_kepler_equation_residual(e):
    M = np.linspace(-3.0, 3.0, 200)
    E = solve_kepler(M, e)
    np.testing.assert_allclose(E - e * np.sin(E), M, atol=1e-11)


def test_two_body_energy_and_angular_momentum_conserved():
    a, e, inc, om, w, ma = 2.7, 0.15, 12.0, 40.0, 130.0, 25.0
    epoch = 2460000.0
    times = epoch + np.array([0.0, 10.0, 123.4, 1000.0, 3650.0])
    r, v = elements_to_state(a, e, inc, om, w, ma, epoch, times)
    energy = 0.5 * np.sum(v ** 2, axis=1) - GM_SUN / np.linalg.norm(r, axis=1)
    expected_energy = -GM_SUN / (2.0 * a)
    np.testing.assert_allclose(energy, expected_energy, rtol=1e-10)
    h = np.cross(r, v)
    h_mag = np.linalg.norm(h, axis=1)
    h_expected = np.sqrt(GM_SUN * a * (1.0 - e ** 2))
    np.testing.assert_allclose(h_mag, h_expected, rtol=1e-10)
    # Angular-momentum direction is fixed in an inertial two-body frame.
    np.testing.assert_allclose(
        h / h_mag[:, None], np.broadcast_to(h[0] / h_mag[0], (len(times), 3)), atol=1e-10
    )


def test_earth_heliocentric_distance_near_one_au():
    r, v = earth_heliocentric_ecliptic(np.array([2458200.0, 2460000.0]))
    dist = np.linalg.norm(r, axis=1)
    assert np.all((dist > 0.98) & (dist < 1.02))
    assert np.all(np.linalg.norm(v, axis=1) > 0.017)
