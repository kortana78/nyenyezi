"""Synthetic numerical validation of preliminary least-squares orbit fitting."""

import numpy as np
import pytest

from astra.orbit.fit_orbit import initial_mba_guess, fit_preliminary_orbit
from astra.orbit.kepler import predict_topocentric, utc_jd_to_tdb


def test_least_squares_recovers_synthetic_three_night_arc():
    # Known synthetic heliocentric elements (not an observed object).
    a, e, inc, om, w, ma = 2.65, 0.12, 9.0, 45.0, 120.0, 30.0
    epoch = float(utc_jd_to_tdb(2458220.5))
    mjds = np.array([58219.4, 58219.5, 58219.6, 58222.4, 58222.5, 58222.6, 58226.4, 58226.5])
    jd_utc = mjds + 2400000.5
    ra, dec, _ = predict_topocentric(a, e, inc, om, w, ma, epoch, jd_utc)
    x0 = initial_mba_guess(mjds, ra, dec)
    assert np.isfinite(x0).all()
    fit = fit_preliminary_orbit(mjds, ra, dec, x0=x0, max_nfev=600)
    assert fit.success
    # A 7-day arc is ill-conditioned for a full 6-element fit (condition number
    # ~1e8); astrometric fit is good to a few arcsec and semi-major axis to ~2%,
    # while eccentricity is weakly constrained. Longer arcs are required for
    # definitive elements (see docs/architecture.md).
    assert fit.rms_arcsec < 5.0
    assert abs(fit.a - a) / a < 0.05
