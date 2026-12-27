"""Two-body Keplerian propagation and topocentric ephemeris prediction.

Reference frames and conventions
--------------------------------
* Orbital elements from JPL SBDB are osculating heliocentric elements in the
  J2000 ecliptic reference frame (equinox J2000), epoch in TDB Julian days.
* Times are barycentric/julian dates in TDB for dynamical propagation; ZTF
  ``OBSJD`` is UTC-based JD at exposure start. The UTC->TDB offset (~69 s in
  2018) is applied explicitly.
* Distances are in au; velocities in au/day; angles in radians internally.
* Observer position uses ITRF geodetic coordinates transformed to GCRS with
  Astropy, then rotated from ICRS equatorial J2000 to ecliptic J2000.

Two-body propagation over multi-year intervals is *approximate*: planetary
perturbations accumulate and can shift predicted positions by arcminutes or
more. This module is used as a coarse prefilter for known-object
identification; authoritative ephemerides from JPL Horizons are required for
final confirmation. Validation against Horizons is provided in
``astra/validation/ephemeris_check.py``.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from astropy.coordinates import EarthLocation, get_body_barycentric
from astropy.time import Time
import astropy.units as u

GAUSSIAN_K = 0.01720209895                 # rad / day^(?) -> au^(3/2)/day
GM_SUN = GAUSSIAN_K ** 2                   # au^3 / day^2 (heliocentric two-body)
C_AU_PER_DAY = 173.144632674               # speed of light in au/day
AU_KM = 149597870.7
OBLIQUITY_J2000 = np.radians(23.439291111)


def utc_jd_to_tdb(jd_utc: np.ndarray | float) -> np.ndarray:
    """Convert UTC Julian Date to TDB Julian Date via Astropy."""
    t = Time(np.asarray(jd_utc, dtype=np.float64), format="jd", scale="utc")
    return np.asarray(t.tdb.jd, dtype=np.float64)


def solve_kepler(mean_anomaly_rad: np.ndarray | float, e: np.ndarray | float,
                 tol: float = 1e-13, max_iter: int = 60) -> np.ndarray:
    """Solve Kepler's equation M = E - e sin(E) with Newton-Raphson."""
    M = np.asarray(mean_anomaly_rad, dtype=np.float64)
    ecc = np.asarray(e, dtype=np.float64)
    M_wrap = (M + np.pi) % (2.0 * np.pi) - np.pi
    # Danby (1988) initial guess; robust for e < 0.99.
    E = M_wrap + 0.85 * ecc * np.sign(np.sin(M_wrap))
    for _ in range(max_iter):
        f = E - ecc * np.sin(E) - M_wrap
        fp = 1.0 - ecc * np.cos(E)
        step = f / fp
        E -= step
        if np.all(np.abs(step) < tol):
            break
    return E


def elements_to_state(
    a: np.ndarray | float,
    e: np.ndarray | float,
    inc_deg: np.ndarray | float,
    om_deg: np.ndarray | float,
    w_deg: np.ndarray | float,
    ma_deg: np.ndarray | float,
    epoch_jd_tdb: np.ndarray | float,
    target_jd_tdb: np.ndarray | float,
) -> tuple[np.ndarray, np.ndarray]:
    """Propagate osculating elements and return heliocentric ecliptic state.

    Returns ``(r_ecl, v_ecl)`` arrays of shape ``(N, 3)`` in au and au/day.
    """
    a = np.atleast_1d(np.asarray(a, dtype=np.float64))
    e = np.atleast_1d(np.asarray(e, dtype=np.float64))
    inc = np.radians(np.atleast_1d(np.asarray(inc_deg, dtype=np.float64)))
    om = np.radians(np.atleast_1d(np.asarray(om_deg, dtype=np.float64)))
    w = np.radians(np.atleast_1d(np.asarray(w_deg, dtype=np.float64)))
    ma0 = np.radians(np.atleast_1d(np.asarray(ma_deg, dtype=np.float64)))
    epoch = np.atleast_1d(np.asarray(epoch_jd_tdb, dtype=np.float64))
    target = np.atleast_1d(np.asarray(target_jd_tdb, dtype=np.float64))

    n = np.sqrt(GM_SUN / a ** 3)
    M = ma0 + n * (target - epoch)
    E = solve_kepler(M, e)
    cos_E, sin_E = np.cos(E), np.sin(E)
    sqrt_one_minus_e2 = np.sqrt(1.0 - e ** 2)
    r = a * (1.0 - e * cos_E)

    # Perifocal position and velocity.
    x_p = a * (cos_E - e)
    y_p = a * sqrt_one_minus_e2 * sin_E
    factor = np.sqrt(GM_SUN * a) / r
    vx_p = -factor * sin_E
    vy_p = factor * sqrt_one_minus_e2 * cos_E

    # Rotation: R = R_z(om) R_x(inc) R_z(w).
    cO, sO = np.cos(om), np.sin(om)
    ci, si = np.cos(inc), np.sin(inc)
    cw, sw = np.cos(w), np.sin(w)
    R = np.empty((len(a), 3, 3), dtype=np.float64)
    R[:, 0, 0] = cO * cw - sO * sw * ci
    R[:, 0, 1] = -cO * sw - sO * cw * ci
    R[:, 0, 2] = sO * si
    R[:, 1, 0] = sO * cw + cO * sw * ci
    R[:, 1, 1] = -sO * sw + cO * cw * ci
    R[:, 1, 2] = -cO * si
    R[:, 2, 0] = sw * si
    R[:, 2, 1] = cw * si
    R[:, 2, 2] = ci

    pos_p = np.stack([x_p, y_p, np.zeros_like(x_p)], axis=-1)[..., None]
    vel_p = np.stack([vx_p, vy_p, np.zeros_like(vx_p)], axis=-1)[..., None]
    r_ecl = (R @ pos_p)[..., 0]
    v_ecl = (R @ vel_p)[..., 0]
    return r_ecl, v_ecl


def icrs_to_ecliptic(vec: np.ndarray) -> np.ndarray:
    """Rotate ICRS equatorial Cartesian vectors to J2000 ecliptic Cartesian."""
    vec = np.asarray(vec, dtype=np.float64)
    c, s = np.cos(OBLIQUITY_J2000), np.sin(OBLIQUITY_J2000)
    x, y, z = vec[..., 0], vec[..., 1], vec[..., 2]
    return np.stack([x, c * y + s * z, -s * y + c * z], axis=-1)


def earth_heliocentric_ecliptic(jd_tdb: np.ndarray | float) -> tuple[np.ndarray, np.ndarray]:
    """Earth heliocentric position/velocity in ecliptic J2000 (au, au/day)."""
    jd = np.atleast_1d(np.asarray(jd_tdb, dtype=np.float64))
    t = Time(jd, format="jd", scale="tdb")
    earth = get_body_barycentric("earth", t).xyz.to_value(u.AU)
    sun = get_body_barycentric("sun", t).xyz.to_value(u.AU)
    pos = icrs_to_ecliptic((earth - sun).T)  # shape (N, 3)
    dt = 0.01
    t_p = Time(jd + dt, format="jd", scale="tdb")
    t_m = Time(jd - dt, format="jd", scale="tdb")
    ep = icrs_to_ecliptic((get_body_barycentric("earth", t_p).xyz - get_body_barycentric("sun", t_p).xyz).to_value(u.AU).T)
    em = icrs_to_ecliptic((get_body_barycentric("earth", t_m).xyz - get_body_barycentric("sun", t_m).xyz).to_value(u.AU).T)
    vel = (ep - em) / (2.0 * dt)
    return pos, vel


@dataclass
class Observatory:
    name: str
    lon_deg: float
    lat_deg: float
    height_m: float

    def gcrs_position_au(self, jd_tdb: np.ndarray | float) -> np.ndarray:
        """Geocentric observer position in ecliptic J2000 (au), shape (N, 3)."""
        jd = np.atleast_1d(np.asarray(jd_tdb, dtype=np.float64))
        loc = EarthLocation.from_geodetic(
            lon=self.lon_deg * u.deg, lat=self.lat_deg * u.deg, height=self.height_m * u.m
        )
        t = Time(jd, format="jd", scale="tdb")
        gcrs = loc.get_gcrs(t).cartesian.xyz.to_value(u.AU)
        return icrs_to_ecliptic(gcrs.T)


# ZTF Palomar Observatory coordinates from science-image FITS headers.
PALOMAR = Observatory("Palomar Observatory", -116.8597, 33.3483, 1706.0)


def ecliptic_to_radec(vec: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Convert ecliptic J2000 Cartesian vectors to ICRS RA/Dec in degrees."""
    c, s = np.cos(OBLIQUITY_J2000), np.sin(OBLIQUITY_J2000)
    x, y, z = vec[..., 0], vec[..., 1], vec[..., 2]
    x_eq = x
    y_eq = c * y - s * z
    z_eq = s * y + c * z
    rho = np.hypot(x_eq, y_eq)
    ra = np.degrees(np.arctan2(y_eq, x_eq)) % 360.0
    dec = np.degrees(np.arctan2(z_eq, rho))
    return ra, dec


def predict_topocentric(
    a: np.ndarray | float,
    e: np.ndarray | float,
    inc_deg: np.ndarray | float,
    om_deg: np.ndarray | float,
    w_deg: np.ndarray | float,
    ma_deg: np.ndarray | float,
    epoch_jd_tdb: np.ndarray | float,
    obs_jd_utc: np.ndarray | float,
    observer: Observatory = PALOMAR,
    light_time_iterations: int = 2,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Predict topocentric ICRS (RA, Dec, delta) for osculating elements.

    Includes one-way light-time correction via fixed-point iteration and the
    observatory's geocentric offset. All input arrays must broadcast to the
    same length.
    """
    a = np.atleast_1d(np.asarray(a, dtype=np.float64))
    obs_jd_tdb = utc_jd_to_tdb(np.atleast_1d(np.asarray(obs_jd_utc, dtype=np.float64)))
    n = max(len(a), len(obs_jd_tdb))
    a, e, inc_deg, om_deg, w_deg, ma_deg, epoch_jd_tdb = np.broadcast_arrays(
        np.asarray(a, dtype=np.float64), np.asarray(e, dtype=np.float64),
        np.asarray(inc_deg, dtype=np.float64), np.asarray(om_deg, dtype=np.float64),
        np.asarray(w_deg, dtype=np.float64), np.asarray(ma_deg, dtype=np.float64),
        np.asarray(epoch_jd_tdb, dtype=np.float64),
    )
    a, e, inc_deg, om_deg, w_deg, ma_deg, epoch_jd_tdb = (
        np.broadcast_to(v, (n,)) for v in (a, e, inc_deg, om_deg, w_deg, ma_deg, epoch_jd_tdb)
    )
    earth_obs, _ = earth_heliocentric_ecliptic(obs_jd_tdb)
    obs_pos = observer.gcrs_position_au(obs_jd_tdb)
    if earth_obs.shape[0] != n:
        earth_obs = np.broadcast_to(earth_obs, (n, 3))
        obs_pos = np.broadcast_to(obs_pos, (n, 3))
    delta = np.full(n, 1.0, dtype=np.float64)
    for _ in range(light_time_iterations):
        t_emit = obs_jd_tdb - delta / C_AU_PER_DAY
        r_ast, _ = elements_to_state(
            a, e, inc_deg, om_deg, w_deg, ma_deg, epoch_jd_tdb, t_emit
        )
        delta = np.linalg.norm(r_ast - earth_obs, axis=-1)
    rho = r_ast - earth_obs - obs_pos
    ra, dec = ecliptic_to_radec(rho)
    return ra, dec, delta
