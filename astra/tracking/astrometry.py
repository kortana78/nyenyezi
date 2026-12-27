"""Gnomonic (TAN) tangent-plane astrometry and linear trajectory fitting.

Celestial positions are projected onto a local tangent plane centred at
``(ra0, dec0)`` using the standard gnomonic equations (Calabretta & Greisen
2002, A&A 395, 1077)::

    xi  = cos(d) sin(a - a0) / denom
    eta = [cos(d0) sin(d) - sin(d0) cos(d) cos(a - a0)] / denom
    denom = sin(d0) sin(d) + cos(d0) cos(d) cos(a - a0)

The exact inverse used here follows Meeus (1998, ch. 4) / SOFA ``iauTpoc2``::

    rho = hypot(xi, eta);  c = atan(rho)
    dec = arcsin(cos(c) sin(d0) + eta sin(c) cos(d0) / rho)
    ra  = a0 + atan2(xi sin(c), rho cos(d0) cos(c) - eta sin(d0) sin(c))

and is validated by round-trip tests to sub-microarcsecond precision.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

RAD_TO_ARCSEC = 180.0 / np.pi * 3600.0
ARCSEC_TO_RAD = 1.0 / RAD_TO_ARCSEC
DAY_TO_SEC = 86400.0


@dataclass
class LinearFit:
    """Weighted linear fit in tangent-plane coordinates (arcsec vs days)."""

    xi0: float                     # arcsec at reference MJD
    eta0: float
    dxi_dt: float                  # arcsec/day (eastward, +xi)
    deta_dt: float                 # arcsec/day (northward, +eta)
    ref_mjd: float
    residual_rms_arcsec: float
    chi2: float
    dof: int
    n_points: int
    speed_arcsec_per_day: float
    speed_arcsec_per_hour: float
    position_angle_deg: float      # direction of motion, E of N
    dxi_dt_err: float
    deta_dt_err: float
    tangent_ra_deg: float
    tangent_dec_deg: float


def angular_separation_arcsec(
    ra1_deg: np.ndarray | float,
    dec1_deg: np.ndarray | float,
    ra2_deg: np.ndarray | float,
    dec2_deg: np.ndarray | float,
) -> np.ndarray | float:
    """Great-circle separation in arcsec (Vincenty formula, stable at small angles)."""
    a1, d1, a2, d2 = map(np.radians, (ra1_deg, dec1_deg, ra2_deg, dec2_deg))
    da = a2 - a1
    dd = d2 - d1
    term = np.cos(d1) * np.cos(d2) * np.sin(da / 2.0) ** 2 + np.sin(dd / 2.0) ** 2
    sep = 2.0 * np.arcsin(np.sqrt(np.clip(term, 0.0, 1.0)))
    return sep * RAD_TO_ARCSEC


def sky_to_tangent(
    ra_deg: np.ndarray | float,
    dec_deg: np.ndarray | float,
    ra0_deg: float,
    dec0_deg: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Project ICRS (ra, dec) into gnomonic tangent plane (xi, eta) in arcsec.

    East is +xi, North is +eta.
    """
    a, d, a0, d0 = map(np.radians, (ra_deg, dec_deg, ra0_deg, dec0_deg))
    da = a - a0
    cos_d = np.cos(d)
    denom = np.sin(d0) * np.sin(d) + np.cos(d0) * cos_d * np.cos(da)
    with np.errstate(divide="ignore", invalid="ignore"):
        xi = np.where(denom > 0, cos_d * np.sin(da) / denom, np.nan)
        eta = np.where(
            denom > 0,
            (np.cos(d0) * np.sin(d) - np.sin(d0) * cos_d * np.cos(da)) / denom,
            np.nan,
        )
    return xi * RAD_TO_ARCSEC, eta * RAD_TO_ARCSEC


def tangent_to_sky(
    xi_arcsec: np.ndarray | float,
    eta_arcsec: np.ndarray | float,
    ra0_deg: float,
    dec0_deg: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Inverse gnomonic projection: tangent plane (xi, eta) arcsec -> ICRS degrees."""
    xi = np.asarray(xi_arcsec, dtype=np.float64) * ARCSEC_TO_RAD
    eta = np.asarray(eta_arcsec, dtype=np.float64) * ARCSEC_TO_RAD
    a0, d0 = np.radians(ra0_deg), np.radians(dec0_deg)
    rho = np.hypot(xi, eta)
    c = np.arctan(rho)
    sinc, cosc = np.sin(c), np.cos(c)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = np.where(
            rho > 0,
            np.arcsin(cosc * np.sin(d0) + (eta * sinc * np.cos(d0)) / rho),
            d0,
        )
        a = np.where(
            rho > 0,
            a0 + np.arctan2(xi * sinc, rho * np.cos(d0) * cosc - eta * np.sin(d0) * sinc),
            a0,
        )
    return np.degrees(a), np.degrees(d)


def fit_linear_tracklet(
    mjds: np.ndarray,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    sigma_arcsec: np.ndarray,
    ref_mjd: float | None = None,
    ra0_deg: float | None = None,
    dec0_deg: float | None = None,
) -> LinearFit:
    """Weighted least-squares linear fit in a local tangent plane.

    Parameters
    ----------
    mjds : array of mid-exposure MJDs (days).
    ra_deg, dec_deg : ICRS positions in degrees.
    sigma_arcsec : per-point 1-sigma positional uncertainty (arcsec).
    ref_mjd : epoch of the fitted origin (defaults to mean MJD).
    ra0_deg, dec0_deg : tangent point (defaults to mean RA/Dec).

    Notes
    -----
    Linear sky motion is an approximation valid over short arcs (hours to a
    few days). Curvature from Earth's parallax and orbital acceleration grows
    with time baseline and is quantified by the residual chi-squared.
    """
    mjds = np.asarray(mjds, dtype=np.float64)
    ra_deg = np.asarray(ra_deg, dtype=np.float64)
    dec_deg = np.asarray(dec_deg, dtype=np.float64)
    sigma = np.asarray(sigma_arcsec, dtype=np.float64)
    n = len(mjds)
    if n < 2:
        raise ValueError("fit_linear_tracklet requires at least 2 detections")
    if np.any(sigma <= 0) or not np.all(np.isfinite(sigma)):
        raise ValueError("Positional uncertainties must be finite and positive")
    ref_mjd = float(np.mean(mjds)) if ref_mjd is None else float(ref_mjd)
    ra0 = float(np.mean(ra_deg)) if ra0_deg is None else float(ra0_deg)
    dec0 = float(np.mean(dec_deg)) if dec0_deg is None else float(dec0_deg)
    xi, eta = sky_to_tangent(ra_deg, dec_deg, ra0, dec0)
    if not (np.all(np.isfinite(xi)) and np.all(np.isfinite(eta))):
        raise ValueError("Tangent-plane projection failed (points too far from tangent point)")

    dt = mjds - ref_mjd
    w = 1.0 / sigma ** 2
    # Design matrix for linear model: y = y0 + (dy/dt) * dt.
    A = np.column_stack([np.ones(n), dt])
    cov_xi = np.linalg.inv(A.T @ (w[:, None] * A))
    cov_eta = cov_xi.copy()
    beta_xi = cov_xi @ (A.T @ (w * xi))
    beta_eta = cov_eta @ (A.T @ (w * eta))
    res_xi = xi - A @ beta_xi
    res_eta = eta - A @ beta_eta
    chi2 = float(np.sum(w * (res_xi ** 2 + res_eta ** 2)))
    dof = max(2 * n - 4, 1)
    rms = float(np.sqrt(np.mean(res_xi ** 2 + res_eta ** 2)))
    dxi, deta = beta_xi[1], beta_eta[1]
    speed = float(np.hypot(dxi, deta))
    pa = float(np.degrees(np.arctan2(dxi, deta)) % 360.0)
    return LinearFit(
        xi0=float(beta_xi[0]), eta0=float(beta_eta[0]),
        dxi_dt=float(dxi), deta_dt=float(deta),
        ref_mjd=ref_mjd,
        residual_rms_arcsec=rms, chi2=chi2, dof=dof, n_points=n,
        speed_arcsec_per_day=speed,
        speed_arcsec_per_hour=speed / 24.0,
        position_angle_deg=pa,
        dxi_dt_err=float(np.sqrt(cov_xi[1, 1])),
        deta_dt_err=float(np.sqrt(cov_eta[1, 1])),
        tangent_ra_deg=ra0, tangent_dec_deg=dec0,
    )


def predict_position(
    fit: LinearFit, mjd: float, ra0_deg: float | None = None, dec0_deg: float | None = None
) -> tuple[float, float]:
    """Predict ICRS (ra, dec) from a linear tracklet fit at an arbitrary MJD."""
    ra0 = fit.tangent_ra_deg if ra0_deg is None else ra0_deg
    dec0 = fit.tangent_dec_deg if dec0_deg is None else dec0_deg
    dt = mjd - fit.ref_mjd
    xi = fit.xi0 + fit.dxi_dt * dt
    eta = fit.eta0 + fit.deta_dt * dt
    return tangent_to_sky(xi, eta, ra0, dec0)


def predict_uncertainty_arcsec(fit: LinearFit, mjd: float, base_sigma_arcsec: float) -> float:
    """Propagate tracklet position uncertainty to another epoch."""
    dt = mjd - fit.ref_mjd
    slope_err = float(np.hypot(fit.dxi_dt_err, fit.deta_dt_err))
    return float(np.hypot(base_sigma_arcsec, slope_err * abs(dt)))
