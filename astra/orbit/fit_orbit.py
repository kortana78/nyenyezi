"""Preliminary least-squares heliocentric orbit determination.

This module fits osculating Keplerian elements to topocentric astrometry using
the propagator in :mod:`astra.orbit.kepler`. It is a *preliminary* orbit
determination tool: short observational arcs (hours) are poorly constrained in
range and range-rate, so results must always be reported with their covariance
and arc-length limitations. Definitive orbits require n-body dynamical models
and multi-opposition astrometry from the MPC/JPL.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.optimize import least_squares

from astra.orbit.kepler import Observatory, PALOMAR, predict_topocentric
from astra.tracking.astrometry import sky_to_tangent


@dataclass
class PreliminaryOrbitFit:
    a: float
    e: float
    inc_deg: float
    om_deg: float
    w_deg: float
    ma_deg: float
    epoch_jd_tdb: float
    rms_arcsec: float
    success: bool
    message: str
    covariance: np.ndarray | None = None
    condition_number: float | None = None


def _element_vector_to_params(x: np.ndarray, epoch: float) -> tuple:
    a, e, inc, om, w, ma = x
    return a, e, inc, om, w, ma, epoch


def initial_mba_guess(
    mjds: np.ndarray, ra_deg: np.ndarray, dec_deg: np.ndarray,
    assumed_a_au: float = 2.7, assumed_e: float = 0.1,
) -> np.ndarray:
    """Construct a rough starting guess from observed angular motion.

    Assumes an object near opposition at heliocentric distance ``assumed_a_au``
    with mostly transverse motion; used only to seed the non-linear solver.
    """
    ra0, dec0 = float(np.mean(ra_deg)), float(np.mean(dec_deg))
    xi, eta = sky_to_tangent(ra_deg, dec_deg, ra0, dec0)
    dt = np.asarray(mjds) - np.mean(mjds)
    vx = float(np.polyfit(dt, xi, 1)[0]) / 86400.0   # arcsec/s
    vy = float(np.polyfit(dt, eta, 1)[0]) / 86400.0
    # Approximate transverse speed at ~2 au geocentric distance.
    delta_au = max(assumed_a_au - 1.0, 0.5)
    v_transverse_au_per_day = np.hypot(vx, vy) * (np.pi / (180.0 * 3600.0)) * delta_au
    e = np.clip(assumed_e, 0.0, 0.6)
    a = assumed_a_au
    ma = float(np.degrees(np.arctan2(v_transverse_au_per_day * 365.25 / a, 1.0)) % 360.0)
    return np.array([a, e, 10.0, ra0 % 360.0, 90.0, ma], dtype=np.float64)


def fit_preliminary_orbit(
    mjds: np.ndarray,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    sigma_arcsec: np.ndarray | None = None,
    observer: Observatory = PALOMAR,
    x0: np.ndarray | None = None,
    max_nfev: int = 400,
) -> PreliminaryOrbitFit:
    """Fit 6 osculating elements at the mean observation TDB epoch.

    Parameters
    ----------
    mjds : mid-exposure UTC MJDs of the astrometric observations.
    ra_deg, dec_deg : ICRS observed positions (degrees).
    sigma_arcsec : per-point uncertainty (defaults to 0.5 arcsec uniform).
    x0 : optional starting vector ``[a, e, i, om, w, ma]``.
    """
    mjds = np.asarray(mjds, dtype=np.float64)
    ra_deg = np.asarray(ra_deg, dtype=np.float64)
    dec_deg = np.asarray(dec_deg, dtype=np.float64)
    if len(mjds) < 4:
        raise ValueError("At least 4 astrometric observations are required")
    sigma = np.full(len(mjds), 0.5) if sigma_arcsec is None else np.asarray(sigma_arcsec, dtype=np.float64)
    ra0, dec0 = float(np.mean(ra_deg)), float(np.mean(dec_deg))
    x_obs, y_obs = sky_to_tangent(ra_deg, dec_deg, ra0, dec0)
    jd_utc = mjds + 2400000.5
    # Fix the osculating epoch near the midpoint of observations.
    from astra.orbit.kepler import utc_jd_to_tdb
    epoch = float(np.mean(utc_jd_to_tdb(jd_utc)))
    if x0 is None:
        x0 = initial_mba_guess(mjds, ra_deg, dec_deg)

    def residual(x: np.ndarray) -> np.ndarray:
        a, e, inc, om, w, ma = x
        if a <= 0.5 or a > 50.0 or not (0.0 <= e < 0.95):
            return np.full(2 * len(mjds), 1e6)
        try:
            ra_p, dec_p, _ = predict_topocentric(a, e, inc, om, w, ma, epoch, jd_utc, observer)
            xp, yp = sky_to_tangent(ra_p, dec_p, ra0, dec0)
        except (ValueError, FloatingPointError):
            return np.full(2 * len(mjds), 1e6)
        out = np.concatenate([(x_obs - xp) / sigma, (y_obs - yp) / sigma])
        return np.where(np.isfinite(out), out, 1e6)

    lb = np.array([0.5, 0.0, 0.0, 0.0, 0.0, 0.0])
    ub = np.array([50.0, 0.95, 180.0, 360.0, 360.0, 360.0])
    # Coarse multi-start search prevents convergence to the anti-solar branch.
    candidates = [x0]
    for a_try in (2.0, 2.6, 3.2):
        for ma_try in np.arange(0.0, 360.0, 45.0):
            candidates.append(np.array([a_try, 0.12, 8.0, ra0 % 360.0, 90.0, ma_try]))
    scores = [float(np.linalg.norm(residual(np.clip(c, lb + 1e-6, ub - 1e-6)))) for c in candidates]
    x0 = np.clip(candidates[int(np.argmin(scores))], lb + 1e-6, ub - 1e-6)
    try:
        sol = least_squares(residual, x0, bounds=(lb, ub), max_nfev=max_nfev, xtol=1e-10, ftol=1e-10)
    except Exception as exc:  # pragma: no cover
        return PreliminaryOrbitFit(*x0, epoch, np.nan, False, str(exc))
    res = sol.fun.reshape(2, len(mjds))
    rms = float(np.sqrt(np.mean((res * sigma[None, :]) ** 2)))
    cov = None
    cond = None
    try:
        J = sol.jac
        u, s, vt = np.linalg.svd(J, full_matrices=False)
        cond = float(s[0] / s[-1]) if s[-1] > 0 else np.inf
        cov = np.linalg.inv(J.T @ J)
    except np.linalg.LinAlgError:
        pass
    return PreliminaryOrbitFit(
        a=float(sol.x[0]), e=float(sol.x[1]), inc_deg=float(sol.x[2]),
        om_deg=float(sol.x[3]), w_deg=float(sol.x[4]), ma_deg=float(sol.x[5]),
        epoch_jd_tdb=epoch, rms_arcsec=rms, success=bool(sol.success),
        message=sol.message, covariance=cov, condition_number=cond,
    )
