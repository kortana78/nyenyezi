"""NYENYEZI-002 Phase 3/7: cross-night linking via range-seeded orbit determination.

Linear/quadratic sky-plane extrapolation fails over multi-night baselines
because of orbital acceleration and topocentric parallax. This module links
two independent nightly tracklets by solving for a heliocentric two-body orbit
from range-seeded least squares over the combined astrometry. The resulting
preliminary orbit (Phase 7) is reported with residuals and covariance; it is
only accepted when the fit is physically plausible and consistent with all
observations. Two-body solutions over short arcs are *preliminary*, never
definitive, and are always checked against JPL Horizons / MPC.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
import logging
from typing import Any

import numpy as np
from scipy.optimize import least_squares

from astra.orbit.kepler import (
    C_AU_PER_DAY, GM_SUN, PALOMAR, earth_heliocentric_ecliptic, ecliptic_to_radec,
    elements_to_state, icrs_to_ecliptic, predict_topocentric, utc_jd_to_tdb,
)
from astra.tracking.astrometry import angular_separation_arcsec, sky_to_tangent

LOGGER = logging.getLogger(__name__)
RAD_TO_DEG = 180.0 / np.pi
AU_PER_DAY_TO_RAD = 1.0  # angular velocity from rad/day times range in au
_EPHEMERIS_CACHE: dict[bytes, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}


@dataclass
class CrossNightSolution:
    success: bool
    a_au: float
    e: float
    inc_deg: float
    om_deg: float
    w_deg: float
    ma_deg: float
    epoch_jd_tdb: float
    rms_arcsec: float
    reduced_chi2: float
    max_residual_arcsec: float
    condition_number: float | None
    n_points: int
    n_nights: int
    baseline_days: float
    message: str = ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def radec_to_unit_ecliptic(ra_deg: float, dec_deg: float) -> np.ndarray:
    """ICRS unit vector -> J2000 ecliptic unit vector."""
    a, d = np.radians(ra_deg), np.radians(dec_deg)
    v = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    return icrs_to_ecliptic(v)


def state_to_elements(r: np.ndarray, v: np.ndarray, epoch_jd_tdb: float) -> np.ndarray:
    """Heliocentric ecliptic state (au, au/day) -> osculating elements."""
    r = np.asarray(r, dtype=np.float64)
    v = np.asarray(v, dtype=np.float64)
    rn = float(np.linalg.norm(r))
    vn2 = float(np.dot(v, v))
    h = np.cross(r, v)
    hn = float(np.linalg.norm(h))
    if rn <= 0 or hn <= 1e-10:
        raise ValueError("Degenerate state vector")
    k = np.array([0.0, 0.0, 1.0])
    n_vec = np.cross(k, h)
    nn = float(np.linalg.norm(n_vec))
    e_vec = ((vn2 - GM_SUN / rn) * r - np.dot(r, v) * v) / GM_SUN
    e = float(np.linalg.norm(e_vec))
    energy = vn2 / 2.0 - GM_SUN / rn
    if energy >= 0:
        raise ValueError("Unbound (hyperbolic) state")
    a = -GM_SUN / (2.0 * energy)
    inc = float(np.arccos(np.clip(h[2] / hn, -1.0, 1.0)))
    if nn > 1e-10:
        om = float(np.arctan2(n_vec[1], n_vec[0]) % (2 * np.pi))
        if n_vec[0] < 0 and abs(n_vec[1]) < 1e-12:
            om = 0.0
    else:
        om = 0.0
    if nn > 1e-10 and e > 1e-10:
        w = float(np.arccos(np.clip(np.dot(n_vec, e_vec) / (nn * e), -1.0, 1.0)))
        if np.dot(np.cross(n_vec, e_vec), h) < 0:
            w = 2 * np.pi - w
    else:
        w = 0.0
    if e > 1e-10:
        nu = float(np.arccos(np.clip(np.dot(e_vec, r) / (e * rn), -1.0, 1.0)))
        if np.dot(r, v) < 0:
            nu = 2 * np.pi - nu
        E = 2.0 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
        M = (E - e * np.sin(E)) % (2 * np.pi)
    else:
        u = float(np.arctan2(np.dot(np.cross(k, n_vec) / max(nn, 1e-12), r),
                             np.dot(n_vec / max(nn, 1e-12), r))) if nn > 1e-10 else 0.0
        M = u % (2 * np.pi)
    return np.array([a, e, np.degrees(inc), np.degrees(om), np.degrees(w), np.degrees(M)])


def solve_cross_night_orbit(
    mjds: np.ndarray,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    sigma_arcsec: np.ndarray,
    ranges_au: tuple[float, ...] = (0.8, 1.2, 1.8, 2.5, 3.5, 5.0),
    radial_kicks: tuple[float, ...] = (-0.012, 0.0, 0.012),
    max_nfev: int = 250,
    max_rms_arcsec: float = 1.8,
    n_seeds: int = 8,
) -> CrossNightSolution:
    """Fit a preliminary two-body orbit to astrometry from >=2 nights."""
    mjds = np.asarray(mjds, dtype=np.float64)
    ra_deg = np.asarray(ra_deg, dtype=np.float64)
    dec_deg = np.asarray(dec_deg, dtype=np.float64)
    sigma = np.asarray(sigma_arcsec, dtype=np.float64)
    if len(mjds) < 4:
        return CrossNightSolution(False, *([np.nan] * 7), np.nan, np.nan, np.nan,
                                  None, len(mjds), 1, 0.0, "insufficient observations")
    order = np.argsort(mjds)
    mjds, ra_deg, dec_deg, sigma = mjds[order], ra_deg[order], dec_deg[order], sigma[order]
    jd_utc = mjds + 2400000.5
    epoch = float(utc_jd_to_tdb(jd_utc[0]))
    ra0, dec0 = float(np.mean(ra_deg)), float(np.mean(dec_deg))
    x_obs, y_obs = sky_to_tangent(ra_deg, dec_deg, ra0, dec0)

    # Observer heliocentric state at first epoch.
    earth0, vearth0 = earth_heliocentric_ecliptic(np.array([epoch]))
    obs0 = PALOMAR.gcrs_position_au(np.array([epoch]))
    R_obs = earth0[0] + obs0[0]
    V_obs = vearth0[0]
    L = radec_to_unit_ecliptic(ra_deg[0], dec_deg[0])
    # Local tangent basis at first epoch in ecliptic coordinates.
    east_eq = np.array([-np.sin(np.radians(ra_deg[0])), np.cos(np.radians(ra_deg[0])), 0.0])
    north_eq = np.array([
        -np.sin(np.radians(dec_deg[0])) * np.cos(np.radians(ra_deg[0])),
        -np.sin(np.radians(dec_deg[0])) * np.sin(np.radians(ra_deg[0])),
        np.cos(np.radians(dec_deg[0])),
    ])
    e_hat = icrs_to_ecliptic(east_eq)
    n_hat = icrs_to_ecliptic(north_eq)
    # Angular velocity from first-night drift (arcsec/day -> rad/day).
    span = max(mjds[min(3, len(mjds) - 1)] - mjds[0], 1e-4)
    vx_rad = np.radians((x_obs[min(3, len(mjds) - 1)] - x_obs[0]) / span / 3600.0)
    vy_rad = np.radians((y_obs[min(3, len(mjds) - 1)] - y_obs[0]) / span / 3600.0)

    t_tdb_all = utc_jd_to_tdb(jd_utc)
    cache_key = np.round(t_tdb_all, 6).tobytes()
    if cache_key not in _EPHEMERIS_CACHE:
        earth_obs_all, _ = earth_heliocentric_ecliptic(t_tdb_all)
        obs_pos_all = PALOMAR.gcrs_position_au(t_tdb_all)
        if len(_EPHEMERIS_CACHE) < 256:
            _EPHEMERIS_CACHE[cache_key] = (earth_obs_all, vearth0, obs_pos_all)
    else:
        earth_obs_all, vearth0, obs_pos_all = _EPHEMERIS_CACHE[cache_key]

    def predict_from_state(r0: np.ndarray, v0: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Propagate a Cartesian heliocentric state with light-time correction."""
        try:
            a0, e0, inc0, om0, w0, ma0 = state_to_elements(r0, v0, epoch)
            if not (0.4 < a0 < 60.0 and 0.0 <= e0 < 0.95):
                return np.full(len(mjds), np.nan), np.full(len(mjds), np.nan)
        except ValueError:
            return np.full(len(mjds), np.nan), np.full(len(mjds), np.nan)
        delta = np.full(len(mjds), 1.0)
        for _ in range(3):
            r_ast, _ = elements_to_state(a0, e0, inc0, om0, w0, ma0, epoch,
                                         t_tdb_all - delta / C_AU_PER_DAY)
            delta = np.linalg.norm(r_ast - earth_obs_all, axis=-1)
        rho = r_ast - earth_obs_all - obs_pos_all
        return ecliptic_to_radec(rho)

    def residuals(x: np.ndarray) -> np.ndarray:
        ra_p, dec_p = predict_from_state(x[:3], x[3:])
        if not (np.all(np.isfinite(ra_p)) and np.all(np.isfinite(dec_p))):
            return np.full(2 * len(mjds), 1e5)
        xp, yp = sky_to_tangent(ra_p, dec_p, ra0, dec0)
        out = np.concatenate([(x_obs - xp) / sigma, (y_obs - yp) / sigma])
        return np.where(np.isfinite(out), out, 1e5)

    seeds = []
    for rho in ranges_au:
        for kick in radial_kicks:
            r = R_obs + rho * L
            v = V_obs + rho * (vx_rad * e_hat + vy_rad * n_hat) + kick * L
            seeds.append(np.concatenate([r, v]))
    lb = np.array([-40.0, -40.0, -40.0, -0.05, -0.05, -0.05])
    ub = np.array([40.0, 40.0, 40.0, 0.05, 0.05, 0.05])
    seeds = sorted(seeds, key=lambda s: float(np.linalg.norm(residuals(np.clip(s, lb + 1e-6, ub - 1e-6)))))
    best_sol = None
    for x0 in seeds[:max(1, n_seeds)]:
        try:
            sol = least_squares(residuals, np.clip(x0, lb + 1e-6, ub - 1e-6),
                                bounds=(lb, ub), max_nfev=max_nfev,
                                xtol=1e-12, ftol=1e-12, x_scale=np.array([1, 1, 1, 0.01, 0.01, 0.01]))
        except Exception:
            continue
        score = float(np.linalg.norm(sol.fun))
        if best_sol is None or score < best_sol[0]:
            best_sol = (score, sol)
    if best_sol is None:
        return CrossNightSolution(False, *([np.nan] * 7), np.nan, np.nan, np.nan,
                                  None, len(mjds), 1, 0.0, "solver failed")
    sol = best_sol[1]
    try:
        a, e, inc, om, w, ma = state_to_elements(sol.x[:3], sol.x[3:], epoch)
        ra_p, dec_p, _ = predict_topocentric(a, e, inc, om, w, ma, epoch, jd_utc)
    except (ValueError, FloatingPointError):
        return CrossNightSolution(False, *([np.nan] * 7), np.nan, np.nan, np.nan,
                                  None, len(mjds), 1, 0.0, "unbound_or_degenerate_solution")
    sep = np.asarray(angular_separation_arcsec(ra_deg, dec_deg, ra_p, dec_p))
    rms = float(np.sqrt(np.mean(sep ** 2)))
    chi2 = float(np.sum((sol.fun.reshape(2, -1)) ** 2))
    red_chi2 = chi2 / max(2 * len(mjds) - 6, 1)
    try:
        _, s, _ = np.linalg.svd(sol.jac, full_matrices=False)
        cond = float(s[0] / s[-1]) if s[-1] > 0 else np.inf
    except Exception:
        cond = None
    nights = int(len(np.unique(np.floor(mjds - 0.5))))
    ok = bool(nights >= 2 and rms <= max_rms_arcsec and 0.8 <= a <= 30.0
              and e < 0.85 and np.isfinite(cond if cond is not None else np.inf))
    return CrossNightSolution(
        success=ok, a_au=float(a), e=float(e), inc_deg=float(inc),
        om_deg=float(om), w_deg=float(w), ma_deg=float(ma),
        epoch_jd_tdb=epoch, rms_arcsec=rms, reduced_chi2=red_chi2,
        max_residual_arcsec=float(np.max(sep)), condition_number=cond,
        n_points=len(mjds), n_nights=nights,
        baseline_days=float(mjds[-1] - mjds[0]),
        message="accepted" if ok else "failed quality gates",
    )
