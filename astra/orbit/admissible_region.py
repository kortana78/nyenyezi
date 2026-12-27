"""NYENYEZI-003 Priority 3: orbit-first discovery engine.

Implements admissible-region / statistical-ranging orbit inference
(Milani et al. 2004; Virtanen et al. 2001; Muinonen et al. 2001) for
ZTF individual-exposure astrometry:

1. A seed pair of same-night detections defines a topocentric direction and
   angular rate. Topocentric range ``rho`` and range-rate ``rhodot`` span the
   admissible region of physical solar-system orbits.
2. For a log-spaced grid of ``rho``, ``rhodot`` is solved to reproduce the
   observed intra-night drift; physical bounds (bound energy, heliocentric
   distance, eccentricity, perihelion) prune unphysical hypotheses.
3. Each admissible orbit hypothesis is propagated with two-body dynamics,
   one-way light time and topocentric parallax to every other exposure epoch.
4. Detections are associated with uncertainty-aware, time-dependent gates;
   every multi-night association is refined by six-parameter orbit least
   squares, and a Bayesian posterior over the admissible region is built by
   importance weighting with exp(-chi^2/2).
5. A Poisson chance-alignment probability and a data-driven null calibration
   (randomisation of per-exposure astrometry) quantify false-positive risk.

All orbit solutions are *preliminary* two-body fits; authoritative JPL
Horizons / MPC confirmation is required before any candidacy claim.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

from astra.orbit.kepler import (
    C_AU_PER_DAY, GM_SUN, PALOMAR, earth_heliocentric_ecliptic,
    ecliptic_to_radec, elements_to_state, icrs_to_ecliptic, utc_jd_to_tdb,
)
from astra.tracking.astrometry import angular_separation_arcsec, sky_to_tangent
from astra.tracking.cross_night import radec_to_unit_ecliptic, state_to_elements

LOGGER = logging.getLogger(__name__)


@dataclass
class AdmissibleHypothesis:
    rho_au: float
    rhodot_au_day: float
    state: np.ndarray          # heliocentric ecliptic (r, v) at epoch1 TDB
    a_au: float
    e: float
    inc_deg: float
    om_deg: float
    w_deg: float
    ma_deg: float
    epoch_jd_tdb: float
    chi2_seed: float


@dataclass
class OrbitFirstCandidate:
    seed_indices: tuple[int, int]
    detection_indices: list[int]
    n_nights: int
    baseline_days: float
    rms_arcsec: float
    reduced_chi2: float
    max_residual_arcsec: float
    p_chance: float
    posterior_weight: float
    a_au: float
    e: float
    inc_deg: float
    om_deg: float
    w_deg: float
    ma_deg: float
    epoch_jd_tdb: float
    rho_au: float
    rhodot_au_day: float
    orbit_uncertainty: dict[str, Any] = field(default_factory=dict)
    residuals_arcsec: list[float] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {k: (v.tolist() if isinstance(v, np.ndarray) else v)
                for k, v in self.__dict__.items()}


def observer_state(jd_utc: np.ndarray | float, observer=PALOMAR):
    """Heliocentric observer state in ecliptic J2000 at UTC JD(s)."""
    jd = np.atleast_1d(np.asarray(jd_utc, dtype=np.float64))
    jd_tdb = utc_jd_to_tdb(jd)
    earth, vearth = earth_heliocentric_ecliptic(jd_tdb)
    obs = observer.gcrs_position_au(jd_tdb)
    R, V = earth + obs, vearth
    if len(jd) == 1:
        return R[0], V[0], jd_tdb[0]
    return R, V, jd_tdb


def tangent_basis(unit_vec: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return orthonormal east/north tangent basis for an ecliptic unit vector."""
    u = unit_vec / np.linalg.norm(unit_vec)
    ref = np.array([0.0, 0.0, 1.0])
    if abs(np.dot(u, ref)) > 0.95:
        ref = np.array([0.0, 1.0, 0.0])
    e_hat = np.cross(ref, u)
    e_hat /= np.linalg.norm(e_hat)
    n_hat = np.cross(u, e_hat)
    return e_hat, n_hat


def admissible_region(
    ra1: float, dec1: float, jd1: float,
    ra2: float, dec2: float, jd2: float,
    sigma_arcsec: float = 0.35,
    rho_grid: np.ndarray | None = None,
    rhodot_offsets: np.ndarray | None = None,
    r_helio_min: float = 0.5,
    r_helio_max: float = 40.0,
    a_max: float = 60.0,
    e_max: float = 0.9,
    q_min: float = 0.25,
) -> list[AdmissibleHypothesis]:
    """Discretise the admissible region of a same-night detection pair."""
    if rho_grid is None:
        rho_grid = np.geomspace(0.08, 5.0, 13)
    if rhodot_offsets is None:
        # Heliocentric bound-orbit range rates are of order Earth's orbital
        # velocity (~0.017 au/day) or smaller.
        rhodot_offsets = np.linspace(-0.03, 0.03, 11)

    R1, V1, t1_tdb = observer_state(jd1)
    R2, V2, t2_tdb = observer_state(jd2)
    u1 = radec_to_unit_ecliptic(ra1, dec1)
    u2 = radec_to_unit_ecliptic(ra2, dec2)
    e1, n1 = tangent_basis(u1)
    dt = float(jd2 - jd1)
    if dt <= 1e-5:
        return []
    # Observed angular velocity (rad/day) in the ecliptic tangent plane.
    x1, y1 = sky_to_tangent(np.array([ra1]), np.array([dec1]), ra1, dec1)
    x2, y2 = sky_to_tangent(np.array([ra2]), np.array([dec2]), ra1, dec1)
    wx = float((x2[0] - x1[0]) / 3600.0 / dt) * np.pi / 180.0
    wy = float((y2[0] - y1[0]) / 3600.0 / dt) * np.pi / 180.0
    omega = wx * e1 + wy * n1
    w_mag = float(np.linalg.norm(omega))

    # Observational angular-rate uncertainty (rad/day) from centroid sigma.
    sigma_rad = np.radians(sigma_arcsec / 3600.0)
    sigma_w = np.sqrt(2.0) * sigma_rad / dt
    e2, n2 = tangent_basis(u2)

    def apparent_unit(a: float, e: float, inc: float, om: float, w: float,
                      ma: float, epoch_emit: float, rho_emit: float) -> np.ndarray | None:
        try:
            r_ast, _ = elements_to_state(a, e, inc, om, w, ma, epoch_emit,
                                         np.array([t2_tdb - rho_emit / C_AU_PER_DAY]))
            delta = r_ast[0] - R2
            return delta / np.linalg.norm(delta)
        except Exception:  # noqa: BLE001
            return None

    out: list[AdmissibleHypothesis] = []
    for rho in rho_grid:
        # The heliocentric state (R1 + rho*u1, V1 + ...) corresponds to the
        # *emission* time t1 - rho/c, not the reception time t1.
        epoch_emit = t1_tdb - rho / C_AU_PER_DAY
        r = R1 + rho * u1
        for rhodot in rhodot_offsets:
            omega_try = omega.copy()
            elems = None
            for _ in range(5):
                v = V1 + rhodot * u1 + rho * omega_try
                try:
                    elems = state_to_elements(r, v, epoch_emit)
                except ValueError:
                    elems = None
                    break
                a, e, inc, om, w, ma = elems
                u2_pred = apparent_unit(a, e, inc, om, w, ma, epoch_emit, rho)
                if u2_pred is None or np.dot(u2_pred, u2) < 0:
                    elems = None
                    break
                d_ang = u2_pred * np.dot(u2_pred, u2) - u2
                de = float(np.dot(d_ang, e2))
                dn = float(np.dot(d_ang, n2))
                if max(abs(de), abs(dn)) < 1e-9:
                    break
                # Jacobian d(residual)/d(omega) = +dt * I (emission-time epoch).
                omega_try -= (de * e2 + dn * n2) / dt
            if elems is None:
                continue
            a, e, inc, om, w, ma = elems
            rn = float(np.linalg.norm(r))
            q = a * (1.0 - e)
            if not (0.3 <= a <= a_max and 0.0 <= e <= e_max and q >= q_min
                    and r_helio_min <= rn <= r_helio_max):
                continue
            u2_pred = apparent_unit(a, e, inc, om, w, ma, epoch_emit, rho)
            if u2_pred is None:
                continue
            sep = float(angular_separation_arcsec(ra2, dec2, *ecliptic_to_radec(u2_pred)))
            chi2 = (sep / max(2.0 * sigma_arcsec, 0.7)) ** 2
            if sep > max(3.0 * sigma_arcsec, 1.0):
                continue
            v = V1 + rhodot * u1 + rho * omega_try
            out.append(AdmissibleHypothesis(
                float(rho), float(rhodot), np.concatenate([r, v]),
                float(a), float(e), float(inc), float(om), float(w), float(ma),
                float(epoch_emit), chi2,
            ))
    return out


def statistical_ranging_refine(
    ra1: float, dec1: float, jd1: float,
    ra3: float, dec3: float, jd3: float,
    h: AdmissibleHypothesis,
    max_iter: int = 5,
    tol_arcsec: float = 1.0,
    r_helio_min: float = 0.5,
    r_helio_max: float = 40.0,
    a_max: float = 60.0,
    e_max: float = 0.9,
    q_min: float = 0.25,
) -> AdmissibleHypothesis | None:
    """Refine (rho, rhodot) from a third epoch (statistical ranging / 3-angle IOD).

    Holding the transverse angular rate fixed at the value implied by the
    seed pair's admissible-region hypothesis, solve the 2x2 nonlinear system
    in (rho, rhodot) so that the propagated apparent direction reproduces the
    third-epoch detection. Physically bound solutions only.
    """
    R1, V1, t1 = observer_state(jd1)
    R3, _, t3 = observer_state(jd3)
    u1 = radec_to_unit_ecliptic(ra1, dec1)
    # Recover transverse angular velocity from the hypothesis state.
    v_top = h.state[3:] - V1
    omega = (v_top - np.dot(v_top, u1) * u1) / h.rho_au
    e3, n3 = tangent_basis(radec_to_unit_ecliptic(ra3, dec3))
    ra0, dec0 = ra3, dec3

    def predict(rho: float, rhodot: float) -> np.ndarray | None:
        epoch = t1 - rho / C_AU_PER_DAY
        r = R1 + rho * u1
        v = V1 + rhodot * u1 + rho * omega
        try:
            a, e, inc, om, w, ma = state_to_elements(r, v, epoch)
            if not (0.3 <= a <= a_max and 0.0 <= e <= e_max and a * (1 - e) >= q_min
                    and r_helio_min <= np.linalg.norm(r) <= r_helio_max):
                return None
            delta = np.full(1, rho)
            for _ in range(2):
                r_ast, _ = elements_to_state(a, e, inc, om, w, ma, epoch,
                                             np.array([t3 - delta[0] / C_AU_PER_DAY]))
                delta = np.linalg.norm(r_ast - R3[None, :], axis=-1)
            ra, dec = ecliptic_to_radec((r_ast - R3[None, :])[0])
            x, y = sky_to_tangent(np.array([ra]), np.array([dec]), ra0, dec0)
            return np.array([float(x[0]), float(y[0])])  # arcsec
        except Exception:  # noqa: BLE001
            return None

    rho, rhodot = float(h.rho_au), float(h.rhodot_au_day)
    f = predict(rho, rhodot)
    if f is None:
        return None
    for _ in range(max_iter + 4):
        if float(np.linalg.norm(f)) <= tol_arcsec:
            break
        drho, drdot = 1e-4, 1e-5
        fr = predict(rho + drho, rhodot)
        fd = predict(rho, rhodot + drdot)
        if fr is None or fd is None:
            return None
        J = np.column_stack([(fr - f) / drho, (fd - f) / drdot])
        try:
            step = np.linalg.solve(J, -f)
        except np.linalg.LinAlgError:
            return None
        step = np.clip(step, [-0.5, -0.025], [0.5, 0.025])
        # Damped line search to stay inside the physically bound region.
        accepted = False
        for damp in (1.0, 0.5, 0.25, 0.125, 0.0625):
            r_try = float(np.clip(rho + damp * step[0], 0.05, 10.0))
            d_try = float(np.clip(rhodot + damp * step[1], -0.04, 0.04))
            f_try = predict(r_try, d_try)
            if f_try is not None and np.linalg.norm(f_try) < np.linalg.norm(f):
                rho, rhodot, f = r_try, d_try, f_try
                accepted = True
                break
        if not accepted:
            break
    if float(np.linalg.norm(f)) > max(2.0 * tol_arcsec, 1.5):
        return None
    epoch = t1 - rho / C_AU_PER_DAY
    r = R1 + rho * u1
    v = V1 + rhodot * u1 + rho * omega
    try:
        a, e, inc, om, w, ma = state_to_elements(r, v, epoch)
    except ValueError:
        return None
    return AdmissibleHypothesis(
        rho, rhodot, np.concatenate([r, v]), float(a), float(e), float(inc),
        float(om), float(w), float(ma), float(epoch), float(np.sum(f ** 2)),
    )


def propagate_hypotheses(
    hyps: list[AdmissibleHypothesis],
    jd_utc: np.ndarray,
) -> np.ndarray:
    """Propagate H hypotheses to E epochs -> (H, E, 2) RA/Dec array.

    Vectorised over hypotheses for each epoch with light-time iteration.
    """
    jd = np.asarray(jd_utc, dtype=np.float64)
    t_tdb = utc_jd_to_tdb(jd)
    earth_all, _ = earth_heliocentric_ecliptic(t_tdb)
    obs_pos = PALOMAR.gcrs_position_au(t_tdb)
    H = len(hyps)
    E = len(jd)
    out = np.full((H, E, 2), np.nan)
    if H == 0:
        return out
    a = np.array([h.a_au for h in hyps])
    e = np.array([h.e for h in hyps])
    inc = np.array([h.inc_deg for h in hyps])
    om = np.array([h.om_deg for h in hyps])
    w = np.array([h.w_deg for h in hyps])
    ma = np.array([h.ma_deg for h in hyps])
    epoch = np.array([h.epoch_jd_tdb for h in hyps])
    rho = np.array([h.rho_au for h in hyps])
    delta = np.tile(rho[:, None], (1, E))
    for _ in range(3):
        target = t_tdb[None, :] - delta / C_AU_PER_DAY
        r_ast, _ = elements_to_state(
            np.broadcast_to(a[:, None], (H, E)).ravel(),
            np.broadcast_to(e[:, None], (H, E)).ravel(),
            np.broadcast_to(inc[:, None], (H, E)).ravel(),
            np.broadcast_to(om[:, None], (H, E)).ravel(),
            np.broadcast_to(w[:, None], (H, E)).ravel(),
            np.broadcast_to(ma[:, None], (H, E)).ravel(),
            np.broadcast_to(epoch[:, None], (H, E)).ravel(),
            target.ravel(),
        )
        delta = np.linalg.norm(r_ast.reshape(H, E, 3) - earth_all[None, :, :], axis=-1)
    los = r_ast.reshape(H, E, 3) - earth_all[None, :, :] - obs_pos[None, :, :]
    ra, dec = ecliptic_to_radec(los.reshape(-1, 3))
    out[:, :, 0] = ra.reshape(H, E)
    out[:, :, 1] = dec.reshape(H, E)
    return out


def refine_orbit_state(
    dets: list[dict[str, Any]], indices: list[int],
    x0: np.ndarray, epoch_jd_tdb: float,
    jd_utc_all: np.ndarray,
    max_nfev: int = 120,
) -> tuple[np.ndarray, float, float, np.ndarray]:
    """Least-squares refinement of a Cartesian heliocentric state."""
    mjds = np.array([float(dets[k]["mid_exposure_mjd"]) for k in indices])
    ra = np.array([float(dets[k]["ra"]) for k in indices])
    dec = np.array([float(dets[k]["dec"]) for k in indices])
    sig = np.array([max(float(dets[k].get("astrometric_sigma_arcsec", 0.35)), 0.2)
                    for k in indices])
    jd_utc = mjds + 2400000.5
    t_tdb = utc_jd_to_tdb(jd_utc)
    R_all, _, _ = observer_state(jd_utc)
    obs_pos = PALOMAR.gcrs_position_au(t_tdb)
    ra0, dec0 = float(np.mean(ra)), float(np.mean(dec))
    x_obs, y_obs = sky_to_tangent(ra, dec, ra0, dec0)
    cosd = np.cos(np.radians(ra0))
    cosd = max(cosd, 0.1)

    def predict(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        try:
            a, e, inc, om, w, ma = state_to_elements(x[:3], x[3:], epoch_jd_tdb)
            if not (0.3 <= a <= 80.0 and 0.0 <= e <= 0.95):
                return np.full(len(jd_utc), np.nan), np.full(len(jd_utc), np.nan)
            delta = np.full(len(jd_utc), 1.0)
            for _ in range(2):
                r_ast, _ = elements_to_state(a, e, inc, om, w, ma, epoch_jd_tdb,
                                             t_tdb - delta / C_AU_PER_DAY)
                delta = np.linalg.norm(r_ast - R_all, axis=-1)
            return ecliptic_to_radec(r_ast - R_all - obs_pos)
        except Exception:  # noqa: BLE001
            return np.full(len(jd_utc), np.nan), np.full(len(jd_utc), np.nan)

    def residuals(x: np.ndarray) -> np.ndarray:
        rp, dp = predict(x)
        if not (np.all(np.isfinite(rp)) and np.all(np.isfinite(dp))):
            return np.full(2 * len(indices), 1e5)
        xp, yp = sky_to_tangent(rp, dp, ra0, dec0)
        return np.concatenate([(x_obs - xp) / sig, (y_obs - yp) / sig])

    lb = np.array([-45.0, -45.0, -45.0, -0.06, -0.06, -0.06])
    ub = -lb
    x0 = np.clip(x0, lb + 1e-8, ub - 1e-8)
    sol = least_squares(residuals, x0, bounds=(lb, ub), max_nfev=max_nfev,
                        xtol=1e-12, ftol=1e-12,
                        x_scale=np.array([1.0, 1.0, 1.0, 0.005, 0.005, 0.005]))
    rp, dp = predict(sol.x)
    if not (np.all(np.isfinite(rp)) and np.all(np.isfinite(dp))):
        return sol.x, np.inf, np.inf, np.array([])
    sep = np.asarray(angular_separation_arcsec(ra, dec, rp, dp))
    rms = float(np.sqrt(np.mean(sep ** 2)))
    chi2 = float(np.sum(sol.fun ** 2))
    return sol.x, rms, chi2, sep


def p_chance_alignment(
    n_dets: int, area_arcsec2: float,
    gate_arcsec: float, n_epochs: int,
    n_hypotheses: int, n_seed_pairs: int,
    n_associated: int,
) -> float:
    """Poisson probability of a chance alignment of n_associated detections.

    Each of the n_epochs exposures has n_dets / area_arcsec2 detections per
    square arcsec; a gate of radius ``gate_arcsec`` covers pi*g^2. The
    probability of randomly finding at least ``n_associated`` detections in
    the gate is approximated by the leading Poisson term multiplied by the
    number of independent trials (seed pairs x admissible hypotheses).
    """
    lam = (n_dets / max(area_arcsec2, 1.0)) * np.pi * gate_arcsec ** 2
    if lam <= 0:
        return 1.0
    from scipy.stats import poisson
    p_one = float(poisson.sf(n_associated - 1, lam * n_epochs))
    return min(1.0, p_one * max(1, n_hypotheses) * max(1, n_seed_pairs))
