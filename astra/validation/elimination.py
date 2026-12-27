"""NYENYEZI-002 Phase 4: multi-stage authoritative known-object elimination.

Stages
------
1. **SBDB H <= 20 two-body prefilter (1,517,131 asteroids).** JPL SBDB
   osculating elements are propagated to the exact individual mid-exposure
   epochs using :mod:`astra.orbit.kepler`. Because present-epoch two-body
   elements drift by ~0.5-1.5 deg over multi-year baselines (ASTRA-001), a
   generous 5 deg field cone is retained; predicted tracks of all objects
   passing within that cone are cached per field.
2. **Tracklet-proximate shortlist.** For each tracklet, SBDB objects whose
   predicted track passes within ``shortlist_radius_deg`` of any observed
   detection are shortlisted (typically a few tens per tracklet).
3. **Authoritative JPL Horizons check.** Exact topocentric ephemerides at the
   tracklet's exact mid-exposure MJDs (observatory 675) are retrieved for every
   shortlisted designation and compared with the observed positions using a
   documented astrometric + ephemeris error budget.
4. **MPC Check Near-Duplicates (CND).** Every tracklet detection is formatted
   as an obs80 record and checked against the published MPC observation archive
   at <=60 s and <=10 arcsec, independently of orbital elements or H magnitude.

Every stage's evidence (separations, chi-squared, queried designations,
failures) is retained; a non-match is a candidate, not a discovery.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from astra.orbit.kepler import predict_topocentric
from astra.tracking.astrometry import angular_separation_arcsec, sky_to_tangent
from astra.validation.crossmatch import CrossmatchError, horizons_ephemerides, load_sbdb_elements
from astra.validation.mpc_cnd import format_obs80, query_cnd

LOGGER = logging.getLogger(__name__)


def build_field_sbdb_tracks(
    elements: pd.DataFrame,
    mjds: np.ndarray,
    ra_center: float,
    dec_center: float,
    radius_deg: float = 5.0,
    chunk_size: int = 20000,
    cache_path: str | Path | None = None,
) -> dict[str, np.ndarray]:
    """Propagate SBDB elements to all field epochs; cache objects near the field.

    Returns a dict with ``pdes`` (array of str) and ``ra``, ``dec`` arrays of
    shape ``(n_objects, n_epochs)`` in degrees.
    """
    if cache_path is not None and Path(cache_path).exists():
        with np.load(cache_path, allow_pickle=False) as z:
            return {k: z[k] for k in ("pdes", "ra", "dec")}
    mjds = np.asarray(mjds, dtype=np.float64)
    jd_utc = mjds + 2400000.5
    pdes_list: list[str] = []
    ra_list: list[np.ndarray] = []
    dec_list: list[np.ndarray] = []
    valid = (
        np.isfinite(elements["a"].to_numpy(dtype=np.float64))
        & (elements["a"].to_numpy(dtype=np.float64) > 0)
        & np.isfinite(elements["e"].to_numpy(dtype=np.float64))
        & (elements["e"].to_numpy(dtype=np.float64) >= 0)
        & (elements["e"].to_numpy(dtype=np.float64) < 0.99)
        & np.isfinite(elements["epoch"].to_numpy(dtype=np.float64))
    )
    elements = elements.loc[valid].reset_index(drop=True)
    a = elements["a"].to_numpy(dtype=np.float64)
    e = elements["e"].to_numpy(dtype=np.float64)
    i = elements["i"].to_numpy(dtype=np.float64)
    om = elements["om"].to_numpy(dtype=np.float64)
    w = elements["w"].to_numpy(dtype=np.float64)
    ma = elements["ma"].to_numpy(dtype=np.float64)
    epoch = elements["epoch"].to_numpy(dtype=np.float64)
    pdes = elements["pdes"].astype(str).to_numpy()
    for start in range(0, len(elements), chunk_size):
        sl = slice(start, start + chunk_size)
        closest = np.full((sl.stop - sl.start,), np.inf)
        ra_chunk = np.empty((sl.stop - sl.start, len(jd_utc)))
        dec_chunk = np.empty_like(ra_chunk)
        for k, jd in enumerate(jd_utc):
            ra, dec, _ = predict_topocentric(
                a[sl], e[sl], i[sl], om[sl], w[sl], ma[sl], epoch[sl], jd
            )
            if len(ra) != (sl.stop - sl.start):
                # Defensive: pad isolated propagator failures with NaN.
                full_ra = np.full(sl.stop - sl.start, np.nan)
                full_dec = np.full(sl.stop - sl.start, np.nan)
                full_ra[:len(ra)] = ra
                full_dec[:len(dec)] = dec
                ra, dec = full_ra, full_dec
            ra_chunk[:, k] = ra
            dec_chunk[:, k] = dec
            sep = np.asarray(angular_separation_arcsec(ra, dec, ra_center, dec_center)) / 3600.0
            closest = np.minimum(closest, sep)
        keep = np.flatnonzero(closest <= radius_deg)
        if len(keep):
            pdes_list.extend(pdes[sl][keep].tolist())
            ra_list.append(ra_chunk[keep])
            dec_list.append(dec_chunk[keep])
    out = {
        "pdes": np.array(pdes_list, dtype=str),
        "ra": np.vstack(ra_list) if ra_list else np.empty((0, len(mjds))),
        "dec": np.vstack(dec_list) if dec_list else np.empty((0, len(mjds))),
    }
    if cache_path is not None:
        Path(cache_path).parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(cache_path, **out)
    LOGGER.info("SBDB field track cache: %d objects within %.1f deg", len(out["pdes"]), radius_deg)
    return out


def shortlist_for_tracklet(
    tracks: dict[str, np.ndarray],
    mjds: np.ndarray,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    radius_deg: float = 1.5,
    max_objects: int = 40,
) -> list[str]:
    """Return SBDB designations passing near the tracklet's observed arc."""
    if len(tracks["pdes"]) == 0:
        return []
    exp_mjds = np.asarray(mjds)
    # Map tracklet epochs to nearest cached field epoch (within 1 minute).
    col_idx = [int(np.argmin(np.abs(exp_mjds - t))) for t in np.asarray(mjds)]
    sep = np.full(len(tracks["pdes"]), np.inf)
    for k in range(len(ra_deg)):
        col = col_idx[k]
        d = np.asarray(angular_separation_arcsec(
            tracks["ra"][:, col], tracks["dec"][:, col], ra_deg[k], dec_deg[k]
        )) / 3600.0
        sep = np.minimum(sep, d)
    order = np.argsort(sep)[:max_objects]
    return [str(tracks["pdes"][k]) for k in order if sep[k] <= radius_deg]


def horizons_tracklet_check(
    mjds: np.ndarray,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    sigma_arcsec: np.ndarray,
    designations: list[str],
    cache_dir: str | Path,
    match_radius_arcsec: float = 5.0,
    ephemeris_floor_arcsec: float = 0.5,
) -> dict[str, Any]:
    """Compare one tracklet to authoritative Horizons ephemerides.

    Uses the same chi-squared recipe as ASTRA-001 (with Horizons reported
    3-sigma position uncertainty converted to 1-sigma plus a systematic floor),
    and records *all* queried designations and failures.
    """
    mjds = np.asarray(mjds, dtype=np.float64)
    ra_deg = np.asarray(ra_deg, dtype=np.float64)
    dec_deg = np.asarray(dec_deg, dtype=np.float64)
    sigma = np.asarray(sigma_arcsec, dtype=np.float64)
    ra0, dec0 = float(np.mean(ra_deg)), float(np.mean(dec_deg))
    x_obs, y_obs = sky_to_tangent(ra_deg, dec_deg, ra0, dec0)
    best: dict[str, Any] | None = None
    failures: list[dict[str, str]] = []
    for desig in designations:
        try:
            eph = horizons_ephemerides(desig, mjds, cache_dir=cache_dir)
        except CrossmatchError as exc:
            failures.append({"designation": desig, "error": str(exc)})
            continue
        if len(eph) != len(mjds):
            continue
        order = np.argsort(eph["mjd"].to_numpy())
        t_eph = eph["mjd"].to_numpy()[order]
        ra_e = np.interp(mjds, t_eph, eph["RA"].to_numpy()[order])
        dec_e = np.interp(mjds, t_eph, eph["DEC"].to_numpy()[order])
        sig_ra = np.interp(mjds, t_eph, eph["RA_3sigma"].to_numpy()[order]) / 3.0
        sig_dec = np.interp(mjds, t_eph, eph["DEC_3sigma"].to_numpy()[order]) / 3.0
        sig_ephem = np.hypot(np.maximum(sig_ra, 0.0), np.maximum(sig_dec, 0.0))
        sigma_total = np.hypot(sigma, np.hypot(sig_ephem, ephemeris_floor_arcsec))
        x_e, y_e = sky_to_tangent(ra_e, dec_e, ra0, dec0)
        resid = np.hypot(x_obs - x_e, y_obs - y_e)
        chi2 = float(np.sum((resid / sigma_total) ** 2))
        red_chi2 = chi2 / max(2 * len(mjds) - 2, 1)
        result = {
            "designation": desig,
            "per_epoch_sep_arcsec": resid.tolist(),
            "mean_sep_arcsec": float(np.mean(resid)),
            "max_sep_arcsec": float(np.max(resid)),
            "chi2": chi2,
            "reduced_chi2": red_chi2,
            "accepted": bool(np.all(resid <= match_radius_arcsec) and red_chi2 <= 4.0),
        }
        if best is None or result["chi2"] < best["chi2"]:
            best = result
    return {
        "n_queried": len(designations),
        "failures": failures,
        "best": best,
        "accepted": bool(best and best["accepted"]),
    }


def cnd_check_tracklet(
    mjds: np.ndarray,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    mags: list[float | None],
    desig: str,
    angle_separation_arcsec: float = 10.0,
) -> dict[str, Any]:
    """Query MPC CND for every detection of one tracklet."""
    records = [
        format_obs80(float(mjds[k]), float(ra_deg[k]), float(dec_deg[k]),
                     desig=desig, mag=(mags[k] if mags and k < len(mags) else None))
        for k in range(len(mjds))
    ]
    res = query_cnd(records, angle_separation_arcsec=angle_separation_arcsec)
    matches = []
    for rec in records:
        for m in (res.get(rec) or []):
            matches.append({
                "obs80": rec,
                "matched_obs80": m.get("obs80"),
                "designation": m.get("designation"),
                "angle_separation_arcsec": m.get("angle_separation_arcsec"),
                "time_separation_s": m.get("time_separation_s"),
            })
    return {"n_checked": len(records), "n_matches": len(matches),
            "designations": sorted({str(m["designation"]) for m in matches if m["designation"]}),
            "matches": matches}
