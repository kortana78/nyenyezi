"""MPC Check Near-Duplicates (CND) API client for authoritative elimination.

Documentation:
    https://docs.minorplanetcenter.net/mpc-ops-docs/apis/cnd/

CND compares observer-supplied MPC1992 80-character observations against every
publicly published MPC observation within configurable time (<=60 s) and angle
(<=10 arcsec) tolerances. This complements JPL Horizons ephemerides: Horizons
covers numbered and well-observed objects with orbits, while CND checks the
full published MPC observation archive for any observation at the same instant
and sky position, independent of our SBDB H-magnitude cut.

No candidate is declared undiscovered on the basis of a CND non-match alone;
CND results are recorded as evidence alongside Horizons ephemeris comparisons.
"""

from __future__ import annotations

import logging
import time
from typing import Any

import numpy as np
import requests

LOGGER = logging.getLogger(__name__)
CND_URL = "https://data.minorplanetcenter.net/api/cnd"


def mjd_to_obs80_date(mjd: float) -> str:
    """MJD -> MPC obs80 date ``YYYY MM DD.DDDDD`` (16 chars, 5 decimal places)."""
    from astropy.time import Time
    t = Time(float(mjd), format="mjd", scale="utc")
    iso = t.isot  # 'YYYY-MM-DDTHH:MM:SS.sss'
    y, m, d = iso[:10].split("-")
    hh, mm, ss = iso[11:].split(":")
    frac_day = (int(hh) * 3600 + int(mm) * 60 + float(ss)) / 86400.0
    frac_str = f"{frac_day:.5f}"[2:7]  # 5 decimal digits
    return f"{y} {m} {d}.{frac_str}"


def format_obs80(
    mjd: float,
    ra_deg: float,
    dec_deg: float,
    desig: str = "ASTRA01",
    mag: float | None = None,
    obscode: str = "I41",
    note1: str = " ",
) -> str:
    """Format an MPC1992 80-column minor-planet observation record."""
    date = mjd_to_obs80_date(mjd)
    ra_h = (ra_deg % 360.0) / 15.0
    rh = int(ra_h)
    rm = int((ra_h - rh) * 60.0)
    rs = (ra_h - rh - rm / 60.0) * 3600.0
    ra_str = f" {rh:02d} {rm:02d} {rs:05.2f} "        # indices 31-43 (13 chars)
    sign = "-" if dec_deg < 0 else "+"
    ad = abs(dec_deg)
    dd = int(ad)
    dm = int((ad - dd) * 60.0)
    ds = (ad - dd - dm / 60.0) * 3600.0
    dec_str = f"{sign}{dd:02d} {dm:02d} {ds:04.1f} "  # indices 44-55 (12 chars)
    desig = desig.strip().ljust(7)[:7]
    rec = (
        f"     {desig} {note1}C{date}{ra_str}{dec_str}"  # 56 chars
        + " " * 9                                      # indices 56-64
        + (f"{mag:5.1f}R" if mag is not None and np.isfinite(mag) else " " * 6)  # indices 65-70
        + " " * 6                                      # indices 71-76
        + obscode                                      # indices 77-79
    )
    if len(rec) != 80:
        raise ValueError(f"obs80 record length {len(rec)} != 80: {rec!r}")
    return rec


def parse_obs80_designation(obs80: str) -> str:
    """Extract designation (cols 6-12) from an obs80 record."""
    return obs80[5:12].strip()


def query_cnd(
    obs80_records: list[str],
    time_separation_s: float = 60.0,
    angle_separation_arcsec: float = 10.0,
    session: requests.Session | None = None,
    max_batch: int = 5000,
    retries: int = 3,
) -> dict[str, list[dict[str, Any]]]:
    """Query MPC CND in batches; returns ``{obs80: [match, ...]}``."""
    sess = session or requests.Session()
    out: dict[str, list[dict[str, Any]]] = {}
    for start in range(0, len(obs80_records), max_batch):
        batch = obs80_records[start:start + max_batch]
        payload = {
            "obs": batch,
            "time_separation_s": time_separation_s,
            "angle_separation_arcsec": angle_separation_arcsec,
        }
        for attempt in range(1, retries + 1):
            try:
                r = sess.get(CND_URL, json=payload, timeout=(20, 180))
                r.raise_for_status()
                data = r.json()
                results = data.get("results", {})
                for key, matches in results.items():
                    enriched = []
                    for m in (matches or []):
                        e = dict(m)
                        e["designation"] = parse_obs80_designation(str(m.get("obs80", "")))
                        enriched.append(e)
                    out[key] = enriched
                break
            except Exception as exc:
                LOGGER.warning("MPC CND batch %d attempt %d failed: %s", start, attempt, exc)
                if attempt == retries:
                    raise RuntimeError(f"MPC CND query failed: {exc}") from exc
                time.sleep(2 ** attempt)
    return out
