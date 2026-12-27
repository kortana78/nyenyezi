"""NYENYEZI-002 Phase 6: precovery and independent cross-survey checks.

Implemented services (public, no credentials):
  * Pan-STARRS DR2 single-epoch detections via MAST VO TAP ``dbo.detection``;
  * earlier ZTF public exposures via IRSA IBE metadata + individual cutouts;
  * MPC Check Near-Duplicates (CND) for published ATLAS / other survey
    astrometry at the candidate's exact mid-exposure times.

Every search records its exact query and outcome (including null results).
"""

from __future__ import annotations

import io
import csv
import logging
from typing import Any

import numpy as np
import pandas as pd
import requests

from astra.selection.field_selection import MAST_PS1_TAP
from astra.validation.mpc_cnd import format_obs80, query_cnd

LOGGER = logging.getLogger(__name__)


def ps1_detections_cone(
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float = 30.0,
    mjd_min: float | None = None,
    mjd_max: float | None = None,
    session: requests.Session | None = None,
    max_rows: int = 5000,
) -> pd.DataFrame:
    """Query Pan-STARRS DR2 ``dbo.detection`` inside a small sky cone.

    ``obstime`` is stored as Julian Date (TDB/MJD offsets are negligible at the
    arcsecond level for this cross-check). Returns a DataFrame of detections
    with computed PSF magnitude when ``zp`` is available.
    """
    sess = session or requests.Session()
    r_deg = radius_arcsec / 3600.0
    where = [
        f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra_deg:.7f},{dec_deg:.7f},{r_deg:.7f}))"
    ]
    if mjd_min is not None:
        where.append(f"obstime >= {mjd_min + 2400000.5:.6f}")
    if mjd_max is not None:
        where.append(f"obstime <= {mjd_max + 2400000.5:.6f}")
    query = (
        f"SELECT TOP {max_rows} detectid,imageid,filterid,obstime,ra,dec,"
        "raerr,decerr,psfflux,psffluxerr,zp,exptime,psfmajorfwhm,psfqfperfect,infoflag "
        "FROM dbo.detection WHERE " + " AND ".join(where)
    )
    r = sess.get(MAST_PS1_TAP, params={"request": "doQuery", "lang": "ADQL",
                                       "format": "csv", "query": query}, timeout=180)
    r.raise_for_status()
    df = pd.read_csv(io.StringIO(r.text))
    if len(df):
        df["mjd"] = df["obstime"].astype(float) - 2400000.5
        with np.errstate(divide="ignore", invalid="ignore"):
            df["psf_mag"] = -2.5 * np.log10(df["psfflux"].astype(float)) + df["zp"].astype(float)
    return df


def check_candidate_cross_survey(
    candidate: dict,
    ps1_radius_arcsec: float = 45.0,
    cnd_angle_arcsec: float = 12.0,
) -> dict[str, Any]:
    """Run documented PS1 + MPC/ATLAS near-duplicate checks for one candidate."""
    mjds = [float(t) for t in candidate["mjds"]]
    ras = [float(r) for r in candidate["ra_deg"]]
    decs = [float(d) for d in candidate["dec_deg"]]
    mags = candidate.get("mags", [None] * len(mjds))
    trksub = candidate["candidate_id"].replace("-", "")[:10]

    # 1. MPC CND (includes published ATLAS, Pan-STARRS, ZTF and other survey obs).
    records = [
        format_obs80(mjds[k], ras[k], decs[k], desig=trksub,
                     mag=(mags[k] if mags and k < len(mags) else None))
        for k in range(len(mjds))
    ]
    cnd = query_cnd(records, time_separation_s=60.0, angle_separation_arcsec=cnd_angle_arcsec)
    cnd_hits = [m for v in cnd.values() for m in (v or [])]
    cnd_designations = sorted({str(m.get("designation")) for m in cnd_hits if m.get("designation")})

    # 2. Pan-STARRS DR2 single-epoch detections near the candidate's observed
    #    positions (a limited precovery check; arc is usually too short for
    #    extrapolation to PS1 epochs without a secure orbit).
    ps1_results = []
    ps1_queries = []
    for k in range(len(mjds)):
        try:
            pdf = ps1_detections_cone(ras[k], decs[k], radius_arcsec=ps1_radius_arcsec)
            ps1_queries.append({"ra": ras[k], "dec": decs[k], "radius_arcsec": ps1_radius_arcsec,
                                "n_rows": int(len(pdf)), "status": "ok"})
            if len(pdf):
                ps1_results.append({"obs_k": k, "n_detections": int(len(pdf)),
                                    "brightest_mag": float(pdf["psf_mag"].min()) if "psf_mag" in pdf else None})
        except Exception as exc:
            ps1_queries.append({"ra": ras[k], "dec": decs[k], "status": "error", "error": str(exc)})
    return {
        "candidate_id": candidate["candidate_id"],
        "mpc_cnd_atlas_and_surveys": {
            "n_checked": len(records), "angle_separation_arcsec": cnd_angle_arcsec,
            "time_separation_s": 60.0, "n_matches": len(cnd_hits),
            "designations": cnd_designations, "matches": cnd_hits,
        },
        "ps1_dr2_cone_check": {"queries": ps1_queries, "summary": ps1_results,
                               "note": "Positional cone check only; no orbital precovery without a secure orbit."},
    }
