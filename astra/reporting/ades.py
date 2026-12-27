"""NYENYEZI-002 Phase 9: draft ADES PSV observation writer (NO automatic submission).

References (read 2026-12-27):
  - https://docs.minorplanetcenter.net/mpc-ops-docs/astrometry/reporting-observations/
  - https://docs.minorplanetcenter.net/mpc-ops-docs/astrometry/discoveries-and-credit/
  - https://docs.minorplanetcenter.net/mpc-ops-docs/archival-submissions/how-to-submit-archival-observations/
  - https://docs.minorplanetcenter.net/mpc-ops-docs/observations/ades-format/
  - https://docs.minorplanetcenter.net/mpc-ops-docs/observations/valid-ades-values/

MPC archival policy (effective 2026-12-11): only verified submitters may submit
observations from public archives; submissions are reviewed by MPC staff, must
prioritise scientifically interesting objects, and may be declined. Therefore
this module only *prepares* correctly formatted ADES PSV drafts for human
review; it never transmits anything to the MPC.

Valid ADES values used: mode=CCD, stn=I41 (ZTF Palomar), astCat=Gaia3,
band=Sr/Sg/Si, notes=Z (survey astrometry from non-survey pipeline).
"""

from __future__ import annotations

from astropy.time import Time
import numpy as np

ADES_HEADER_FIELDS = (
    "permID", "trkSub", "mode", "stn", "obsTime", "ra", "dec",
    "rmsRA", "rmsDec", "rmsCorr", "astCat", "mag", "rmsMag", "band",
    "photCat", "logSNR", "notes", "remarks",
)
BAND_MAP = {"zr": "Sr", "zg": "Sg", "zi": "Si", "r": "Sr", "g": "Sg", "i": "Si"}


def mjd_to_ades_utc(mjd: float) -> str:
    """Mid-exposure MJD -> ISO-8601 UTC string ``YYYY-MM-DDTHH:MM:SS.sssZ``."""
    t = Time(float(mjd), format="mjd", scale="utc")
    return t.isot + "Z"


def candidate_to_ades_rows(candidate: dict, trk_sub: str, notes: str = "Z",
                           remarks: str = "NYENYEZI-002 archival candidate; draft for review") -> list[dict[str, str]]:
    """Convert one vetted candidate dossier into ADES PSV row dictionaries."""
    rows = []
    for k in range(len(candidate["mjds"])):
        band = BAND_MAP.get(str(candidate.get("filtercode", [""] * len(candidate["mjds"]))[k]), "UNK")
        mag = candidate["mags"][k] if candidate.get("mags") else None
        mag_err = candidate.get("mag_errs", [None] * len(candidate["mjds"]))[k]
        sigma = float(candidate["sigma_arcsec"][k])
        snr = float(candidate["snrs"][k])
        rows.append({
            "permID": "",
            "trkSub": trk_sub,
            "mode": "CCD",
            "stn": "I41",
            "obsTime": mjd_to_ades_utc(candidate["mjds"][k]),
            "ra": f"{float(candidate['ra_deg'][k]):.7f}",
            "dec": f"{float(candidate['dec_deg'][k]):.7f}",
            "rmsRA": f"{sigma:.3f}",
            "rmsDec": f"{sigma:.3f}",
            "rmsCorr": "0.00",
            "astCat": "Gaia3",
            "mag": f"{mag:.3f}" if mag is not None and np.isfinite(mag) else "",
            "rmsMag": f"{mag_err:.3f}" if mag_err is not None and np.isfinite(mag_err) else "",
            "band": band,
            "photCat": "",
            "logSNR": f"{np.log10(snr):.3f}" if snr > 0 else "",
            "notes": notes,
            "remarks": remarks,
        })
    return rows


def write_ades_psv(rows: list[dict[str, str]], path: str,
                   submitter: str = "Isaac Kaimfa",
                   institution: str = "NYENYEZI") -> None:
    """Write a draft ADES 2022 PSV file with MPC-compliant header comments."""
    from pathlib import Path
    lines = [
        "# version=2022",
        "# observatory",
        "! stn I41",
        "! name Zwicky Transient Facility, Palomar Observatory",
        "# submitter",
        f"! name {submitter}",
        f"! institution {institution}",
        "# DRAFT - NOT FOR SUBMISSION (MPC archival verification required)",
        " |".join(ADES_HEADER_FIELDS),
    ]
    for r in rows:
        lines.append(" |".join(str(r.get(f, "")) for f in ADES_HEADER_FIELDS))
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("\n".join(lines) + "\n", encoding="ascii")
