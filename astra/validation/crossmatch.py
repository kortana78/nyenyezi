"""Uncertainty-aware cross-identification against JPL SBDB and Horizons.

Procedure
---------
1. **Coarse prefilter (local two-body propagation).** JPL SBDB osculating
   elements are propagated to the observation epochs with the Keplerian
   model in :mod:`astra.orbit.kepler`, including light-time and topocentric
   corrections. Because SBDB elements are osculating at a recent epoch while
   ASTRA-001 uses 2018 observations, multi-year planetary perturbations cause
   two-body errors of order 0.5-1.5 degrees (quantified in
   ``docs/validation_report.md``). A deliberately generous prefilter radius
   (default 1.5 deg) prevents missing perturbed objects.
2. **Authoritative ephemeris check (JPL Horizons).** Every prefilter candidate
   is evaluated with JPL Horizons at the exact mid-exposure epochs for
   observatory code 675 (Palomar). Horizons uses full n-body dynamics and the
   best available astrometric solution.
3. **Statistical association.** Observed positions are compared to Horizons
   predictions in the tangent plane. A match requires consistency across all
   tracklet epochs, using a chi-squared statistic built from per-detection
   astrometric uncertainty plus a documented ephemeris systematic error floor.

No object is rejected or accepted on an arbitrary positional threshold alone;
all tolerances are declared in ``configs/astra001.yaml`` and justified by the
astrometric error budget.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from astroquery.jplhorizons import Horizons

from astra.orbit.kepler import predict_topocentric
from astra.tracking.astrometry import angular_separation_arcsec, sky_to_tangent

LOGGER = logging.getLogger(__name__)
OBSERVATORY_CODE = "675"  # Palomar Observatory


class CrossmatchError(RuntimeError):
    """Raised when an external ephemeris service cannot be queried."""


def load_sbdb_elements(path: str | Path) -> pd.DataFrame:
    """Load JPL SBDB Query API JSON output into a typed DataFrame."""
    with Path(path).open("r", encoding="utf-8") as fh:
        payload = json.load(fh)
    fields = payload["fields"]
    data = payload["data"]
    df = pd.DataFrame(data, columns=fields)
    for col in ("a", "e", "i", "om", "w", "ma", "epoch", "H"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    if "condition_code" in df.columns:
        df["condition_code"] = pd.to_numeric(df["condition_code"], errors="coerce")
    df = df.dropna(subset=["a", "e", "i", "om", "w", "ma", "epoch"])
    return df


def prefilter_sbdb(
    elements: pd.DataFrame,
    mjds: np.ndarray,
    ra_center_deg: float,
    dec_center_deg: float,
    radius_deg: float = 1.5,
    max_h_mag: float | None = None,
    chunk_size: int = 20000,
) -> pd.DataFrame:
    """Return SBDB rows whose two-body predicted track passes near the field.

    An object is retained if *at least one* predicted position over the input
    epochs lies within ``radius_deg`` of ``(ra_center_deg, dec_center_deg)``.
    """
    mjds = np.asarray(mjds, dtype=np.float64)
    jd_utc = mjds + 2400000.5
    df = elements.copy()
    if max_h_mag is not None and "H" in df.columns:
        df = df[df["H"] <= max_h_mag]
    hits: list[pd.DataFrame] = []
    for start in range(0, len(df), chunk_size):
        chunk = df.iloc[start:start + chunk_size]
        closest = np.full(len(chunk), np.inf)
        for jd in jd_utc:
            ra, dec, _ = predict_topocentric(
                chunk["a"].to_numpy(), chunk["e"].to_numpy(),
                chunk["i"].to_numpy(), chunk["om"].to_numpy(),
                chunk["w"].to_numpy(), chunk["ma"].to_numpy(),
                chunk["epoch"].to_numpy(), jd,
            )
            sep = np.asarray(angular_separation_arcsec(
                ra, dec, ra_center_deg, dec_center_deg
            )) / 3600.0
            closest = np.minimum(closest, sep)
        selected = chunk[closest <= radius_deg].copy()
        if len(selected):
            selected["prefilter_sep_deg"] = closest[closest <= radius_deg]
            hits.append(selected)
    if not hits:
        return pd.DataFrame(columns=list(elements.columns) + ["prefilter_sep_deg"])
    return pd.concat(hits, ignore_index=True).sort_values("prefilter_sep_deg")


def horizons_ephemerides(
    designation: str,
    mjds: np.ndarray,
    cache_dir: str | Path | None = None,
    observatory: str = OBSERVATORY_CODE,
) -> pd.DataFrame:
    """Fetch (and cache) authoritative JPL Horizons topocentric ephemerides.

    The on-disk cache is append-only per designation and stores arbitrary
    mid-exposure MJDs. Requests for epochs already cached are served locally;
    only missing epochs trigger a Horizons query. The returned table always has
    exactly one row per requested MJD, in the requested order (preserving the
    ASTRA-001 interface).
    """
    mjds = np.asarray(mjds, dtype=np.float64)
    cache: Path | None = None
    cached_df: pd.DataFrame | None = None
    if cache_dir is not None:
        cache = Path(cache_dir)
        cache.mkdir(parents=True, exist_ok=True)
        safe = "".join(c if c.isalnum() or c in "._-" else "_" for c in designation)
        cache_file = cache / f"{safe}.csv"
        if cache_file.exists():
            cached_df = pd.read_csv(cache_file)
            if len(cached_df.columns) == len(mjds) and np.allclose(
                cached_df["mjd"].to_numpy(), mjds, atol=1e-6
            ):
                return cached_df
    cached_mjds = (cached_df["mjd"].to_numpy(dtype=np.float64)
                   if cached_df is not None and len(cached_df) else np.array([], dtype=np.float64))
    missing = np.array([t for t in mjds if not np.any(np.abs(cached_mjds - t) < 1e-6)], dtype=np.float64)
    if len(missing) > 0:
        try:
            obj = Horizons(id=designation, id_type="smallbody", location=observatory,
                           epochs=missing.tolist())
            eph = obj.ephemerides(quantities="1,2,3,4,8,9,14,19,20,21,23,24,25,26,27,31,32,33,36,37,38")
        except Exception as exc:
            raise CrossmatchError(f"Horizons query failed for {designation}: {exc}") from exc
        df_new = pd.DataFrame({
            "designation": designation,
            "mjd": np.asarray(eph["datetime_jd"], dtype=np.float64) - 2400000.5,
            "RA": np.asarray(eph["RA"], dtype=np.float64),
            "DEC": np.asarray(eph["DEC"], dtype=np.float64),
            "V": np.asarray(eph["V"], dtype=np.float64),
            "RA_rate": np.asarray(eph["RA_rate"], dtype=np.float64),
            "DEC_rate": np.asarray(eph["DEC_rate"], dtype=np.float64),
            "delta": np.asarray(eph["delta"], dtype=np.float64),
            "RA_3sigma": np.asarray(eph["RA_3sigma"], dtype=np.float64),
            "DEC_3sigma": np.asarray(eph["DEC_3sigma"], dtype=np.float64),
        })
        if cached_df is not None and len(cached_df):
            cached_df = pd.concat([cached_df, df_new], ignore_index=True)
        else:
            cached_df = df_new
        if cache is not None:
            cached_df.to_csv(cache_file, index=False)
    rows = []
    cmjds = cached_df["mjd"].to_numpy(dtype=np.float64)
    for t in mjds:
        k = int(np.argmin(np.abs(cmjds - t)))
        rows.append(cached_df.iloc[k])
    return pd.DataFrame(rows).reset_index(drop=True)


def match_tracklet_to_horizons(
    mjds: np.ndarray,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    sigma_arcsec: np.ndarray,
    candidates: pd.DataFrame,
    cache_dir: str | Path | None = None,
    match_radius_arcsec: float = 5.0,
    ephemeris_floor_arcsec: float = 0.5,
) -> dict[str, Any] | None:
    """Compare one tracklet against Horizons ephemerides of candidate objects.

    The positional error budget per epoch is::

        sigma_total^2 = sigma_astrometric^2 + sigma_ephemeris^2

    where ``sigma_ephemeris`` includes Horizons' reported 3-sigma position
    uncertainty (converted to 1-sigma) and a systematic floor for ephemeris
    modelling. A successful match requires every epoch separation to be below
    ``match_radius_arcsec`` and reduced chi-squared below 4.
    """
    mjds = np.asarray(mjds, dtype=np.float64)
    ra_deg = np.asarray(ra_deg, dtype=np.float64)
    dec_deg = np.asarray(dec_deg, dtype=np.float64)
    sigma = np.asarray(sigma_arcsec, dtype=np.float64)
    ra0, dec0 = float(np.mean(ra_deg)), float(np.mean(dec_deg))
    x_obs, y_obs = sky_to_tangent(ra_deg, dec_deg, ra0, dec0)
    best: dict[str, Any] | None = None
    failures: list[dict[str, str]] = []

    for _, row in candidates.iterrows():
        desig = str(row["pdes"])
        try:
            eph = horizons_ephemerides(desig, mjds, cache_dir=cache_dir)
        except CrossmatchError as exc:
            failures.append({"designation": desig, "error": str(exc)})
            continue
        if len(eph) != len(mjds):
            continue
        # Interpolate in time in case Horizons rounding shifts epochs slightly.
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
            "full_name": str(row.get("full_name", "")),
            "prefilter_sep_deg": float(row.get("prefilter_sep_deg", np.nan)),
            "per_epoch_sep_arcsec": resid.tolist(),
            "mean_sep_arcsec": float(np.mean(resid)),
            "max_sep_arcsec": float(np.max(resid)),
            "chi2": chi2,
            "reduced_chi2": red_chi2,
            "sigma_total_arcsec": sigma_total.tolist(),
            "V_mag_horizons": eph["V"].to_numpy()[order].tolist(),
            "conditions_code": row.get("condition_code"),
            "accepted": bool(np.all(resid <= match_radius_arcsec) and red_chi2 <= 4.0),
        }
        if best is None or result["chi2"] < best["chi2"]:
            best = result
    if best is not None:
        best["horizons_query_failures"] = failures
        best["n_queried"] = len(candidates)
    return best


def crossmatch_tracklets(
    tracklets: list[Any],
    candidates: pd.DataFrame,
    cache_dir: str | Path | None = None,
    match_radius_arcsec: float = 5.0,
) -> list[dict[str, Any]]:
    """Attach known-object cross-match results to every tracklet."""
    results: list[dict[str, Any]] = []
    for trk in tracklets:
        match = match_tracklet_to_horizons(
            np.asarray(trk.mjds),
            np.asarray(trk.ra_deg),
            np.asarray(trk.dec_deg),
            np.asarray(trk.sigma_arcsec),
            candidates,
            cache_dir=cache_dir,
            match_radius_arcsec=match_radius_arcsec,
        )
        trk.crossmatch = match or {}
        trk.status = "known_object_match" if (match and match["accepted"]) else "unmatched_candidate"
        results.append({
            "tracklet_id": trk.tracklet_id,
            "status": trk.status,
            "match": match,
        })
    return results
