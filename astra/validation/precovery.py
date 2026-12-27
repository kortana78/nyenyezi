"""NYENYEZI-002 Phase 6: orbit-guided precovery in public archives.

Given a candidate's preliminary orbital solution, predict topocentric positions
at earlier/later epochs and search:
  * Pan-STARRS DR2 single-epoch detections (MAST VO TAP dbo.detection);
  * earlier ZTF public science exposures (IRSA IBE metadata + individual FITS
    cutouts, never co-added).

All attempted searches and their outcomes (including null results) are recorded.
A precovery detection is only accepted if it is positionally consistent with
the orbit at the reported mid-exposure time and has plausible PSF morphology.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from astra.orbit.kepler import predict_topocentric
from astra.validation.cross_survey import ps1_detections_cone
from astra.validation.mpc_cnd import format_obs80, query_cnd

LOGGER = logging.getLogger(__name__)


def orbit_positions(orbit: dict, mjds: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    return predict_topocentric(
        orbit["a_au"], orbit["e"], orbit["inc_deg"], orbit["om_deg"],
        orbit["w_deg"], orbit["ma_deg"], orbit["epoch_jd_tdb"],
        np.asarray(mjds, dtype=np.float64) + 2400000.5,
    )


def ps1_orbit_precovery(
    candidate: dict,
    mjds: np.ndarray,
    radius_arcsec: float = 30.0,
) -> dict[str, Any]:
    """Search PS1 DR2 detections near orbit-predicted positions at given MJDs."""
    orbit = candidate["orbit_solution"]
    ra, dec, delta = orbit_positions(orbit, mjds)
    results = []
    for t, pra, pdec, pdelta in zip(mjds, ra, dec, delta):
        try:
            df = ps1_detections_cone(float(pra), float(pdec), radius_arcsec=radius_arcsec)
            close = []
            if len(df) and "psf_mag" in df:
                for _, row in df.iterrows():
                    from astra.tracking.astrometry import angular_separation_arcsec
                    sep = float(angular_separation_arcsec(row["ra"], row["dec"], pra, pdec))
                    if sep <= radius_arcsec:
                        close.append({
                            "mjd": float(row["mjd"]), "ra": float(row["ra"]),
                            "dec": float(row["dec"]), "sep_arcsec": sep,
                            "psf_mag": float(row["psf_mag"]),
                            "imageid": int(row["imageid"]),
                        })
            results.append({"predicted_mjd": float(t), "pred_ra": float(pra),
                            "pred_dec": float(pdec), "pred_delta_au": float(pdelta),
                            "query_radius_arcsec": radius_arcsec,
                            "n_ps1_detections": int(len(df)),
                            "closest": sorted(close, key=lambda x: x["sep_arcsec"])[:5]})
        except Exception as exc:
            results.append({"predicted_mjd": float(t), "pred_ra": float(pra),
                            "pred_dec": float(pdec), "error": str(exc)})
    return {"candidate_id": candidate.get("candidate_id"), "survey": "Pan-STARRS DR2",
            "note": "Positional precovery using preliminary two-body orbit; requires orbital plausibility.",
            "epochs": results}


def ztf_precovery_metadata(
    candidate: dict,
    ra_deg: float,
    dec_deg: float,
    jd_min: float = 2457900.0,
    jd_max: float = 2460800.0,
) -> dict[str, Any]:
    """Query IRSA ZTF metadata for earlier/later exposures covering a sky position."""
    from astra.selection.field_selection import MetadataQuerier
    q = MetadataQuerier()
    try:
        recs = q.query(ra_deg, dec_deg, jd_min, jd_max)
        return {
            "survey": "ZTF/IRSA", "ra_deg": ra_deg, "dec_deg": dec_deg,
            "jd_range": [jd_min, jd_max], "n_exposures": len(recs),
            "obsids": [r.obsid for r in recs[:100]],
            "mid_exposure_mjds": [r.mid_exposure_mjd for r in recs[:100]],
        }
    except Exception as exc:
        return {"survey": "ZTF/IRSA", "ra_deg": ra_deg, "dec_deg": dec_deg,
                "error": str(exc)}


def mpc_cnd_precovery_check(candidate: dict, angle_separation_arcsec: float = 12.0) -> dict[str, Any]:
    """Check candidate's reported astrometry against published MPC observations."""
    mjds = candidate["mjds"]
    ras = candidate["ra_deg"]
    decs = candidate["dec_deg"]
    mags = candidate.get("mags", [None] * len(mjds))
    desig = str(candidate.get("candidate_id", "ASTRA0001")).replace("-", "")[:10]
    recs = [format_obs80(float(mjds[k]), float(ras[k]), float(decs[k]),
                         desig=desig, mag=(mags[k] if mags and k < len(mags) else None))
            for k in range(len(mjds))]
    res = query_cnd(recs, angle_separation_arcsec=angle_separation_arcsec)
    hits = [m for v in res.values() for m in (v or [])]
    return {"n_checked": len(recs), "n_matches": len(hits),
            "designations": sorted({str(m.get("designation")) for m in hits if m.get("designation")}),
            "matches": hits}
