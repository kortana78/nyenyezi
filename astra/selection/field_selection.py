"""NYENYEZI-002 Phase 1: metadata-driven ZTF search-field selection.

The selector scores real IRSA ZTF science-exposure metadata over candidate
ecliptic fields, using only public archive records. Candidate sky positions
are generated on an ecliptic grid (moving asteroids concentrate near the
ecliptic), then scored on:

* number of exposures in a *single* dominant ZTF subfield (field, ccdid, qid)
  so that server-side cutouts from different dithers cover a common sky area;
* number of distinct observing nights and the temporal baseline;
* per-night multiplicity (needed to build nightly tracklets);
* exposure depth (``maglimit``), seeing, airmass and INFOBITS quality;
* stellar crowding from Gaia DR3 counts of G < 20 sources within 0.25 deg;
* availability of independent survey coverage (Pan-STARRS / ATLAS overlap and
  Galactic latitude), checked with real MAST/ATLAS footprint queries where
  available.

Every selected field stores the exact metadata-derived reason for its
selection so the ranking is auditable.
"""

from __future__ import annotations

import csv
import io
import json
import logging
import math
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any
from urllib.parse import urlencode

import numpy as np
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u

from astra.core.provenance import ObservationRecord, utc_now_iso
from astra.ingestion.ztf import IBE_SEARCH_BASE, METADATA_COLUMNS

LOGGER = logging.getLogger(__name__)

IRSA_META_COLUMNS = [
    "field", "ccdid", "qid", "rcid", "fid", "filtercode", "pid", "nid", "expid",
    "obsdate", "obsjd", "exptime", "filefracday", "imgtypecode", "infobits",
    "seeing", "airmass", "maglimit", "moonillf", "moonesb",
    "crpix1", "crpix2", "crval1", "crval2", "cd11", "cd12", "cd21", "cd22",
    "ra", "dec",
]
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
MAST_PS1_TAP = "https://mast.stsci.edu/vo-tap/api/v0.1/ps1dr2/sync"


@dataclass
class FieldScore:
    """All Phase-1 selection metrics for one candidate field centre."""

    ra_deg: float
    dec_deg: float
    ecliptic_lon_deg: float
    ecliptic_lat_deg: float
    galactic_lat_deg: float
    dominant_subfield: str = ""
    cutout_ra_deg: float = float("nan")
    cutout_dec_deg: float = float("nan")
    n_exposures_grid: int = 0
    n_exposures_subfield: int = 0
    n_nights: int = 0
    n_nights_multi_exp: int = 0
    baseline_days: float = 0.0
    median_seeing_arcsec: float = float("nan")
    p80_seeing_arcsec: float = float("nan")
    median_maglimit: float = float("nan")
    median_airmass: float = float("nan")
    frac_infobits_zero: float = float("nan")
    median_moon_illf: float = float("nan")
    gaia_g20_025deg: float = float("nan")
    ps1_coverage_images: int = -1
    independent_survey_ok: bool = False
    quality_score: float = 0.0
    cadence_score: float = 0.0
    depth_score: float = 0.0
    crowding_score: float = 0.0
    independent_score: float = 0.0
    total_score: float = 0.0
    rank: int = 0
    reasons: list[str] = field(default_factory=list)
    selected_exposure_obsids: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def generate_ecliptic_grid(
    lon_step_deg: float = 20.0,
    latitudes_deg: tuple[float, ...] = (-12.0, 0.0, 12.0),
) -> list[tuple[float, float, float, float]]:
    """Return ``(ra, dec, ecl_lon, ecl_lat)`` for a regular ecliptic grid."""
    out = []
    for lon in np.arange(0.0, 360.0, lon_step_deg):
        for lat in latitudes_deg:
            c = SkyCoord(lon * u.deg, lat * u.deg, frame="geocentrictrueecliptic").icrs
            out.append((float(c.ra.deg), float(c.dec.deg), float(lon), float(lat)))
    return out


class MetadataQuerier:
    """Throttled, retrying IRSA IBE science-metadata client."""

    def __init__(self, timeout: tuple[float, float] = (20.0, 120.0), max_retries: int = 4):
        self.session = requests.Session()
        self.timeout = timeout
        self.max_retries = max_retries
        self._last_t = 0.0

    def _get(self, url: str) -> requests.Response:
        last = None
        for attempt in range(1, self.max_retries + 1):
            dt = time.monotonic() - self._last_t
            if dt < 0.25:
                time.sleep(0.25 - dt)
            self._last_t = time.monotonic()
            try:
                r = self.session.get(url, timeout=self.timeout)
                if r.status_code == 200:
                    return r
                last = RuntimeError(f"HTTP {r.status_code}: {r.text[:200]}")
                if 400 <= r.status_code < 500 and r.status_code not in (408, 429):
                    raise last
            except (requests.RequestException, RuntimeError) as exc:
                last = exc
                LOGGER.warning("Metadata attempt %d failed: %s", attempt, exc)
            time.sleep(2.0 ** attempt)
        raise RuntimeError(f"IRSA metadata query failed: {last}")

    def query(
        self,
        ra_deg: float,
        dec_deg: float,
        jd_min: float,
        jd_max: float,
        max_infobits: int = 33554432,
    ) -> list[ObservationRecord]:
        where = (
            f"obsjd>{jd_min:.8f} AND obsjd<{jd_max:.8f} "
            f"AND infobits<{max_infobits} AND imgtypecode='o'"
        )
        url = IBE_SEARCH_BASE + "?" + urlencode({
            "POS": f"{ra_deg:.7f},{dec_deg:.7f}",
            "WHERE": where,
            "COLUMNS": ",".join(IRSA_META_COLUMNS),
            "ct": "csv",
        })
        r = self._get(url)
        text = r.text.strip()
        if not text or text.startswith("<?xml"):
            raise RuntimeError(f"Unexpected metadata response: {text[:300]}")
        records = []
        for row in csv.DictReader(io.StringIO(text)):
            try:
                rec = ObservationRecord.from_metadata_row(row, source_url=url)
                if rec.imgtypecode == "o":
                    records.append(rec)
            except (KeyError, ValueError, TypeError) as exc:
                LOGGER.warning("Skipping metadata row: %s", exc)
        records.sort(key=lambda r: r.mid_exposure_mjd)
        return records


def gaia_star_density(
    ra_deg: float,
    dec_deg: float,
    radius_deg: float = 0.25,
    g_max: float = 20.0,
    session: requests.Session | None = None,
) -> int:
    """Gaia DR3 count of sources with G < ``g_max`` inside a cone.

    Returns -1 when the Gaia TAP service is overloaded/unreachable, so that a
    missing measurement is never silently treated as zero crowding.
    """
    sess = session or requests.Session()
    query = (
        "SELECT COUNT(*) AS n FROM gaiadr3.gaia_source "
        "WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
        f"CIRCLE('ICRS',{ra_deg:.7f},{dec_deg:.7f},{radius_deg:.5f})) "
        f"AND phot_g_mean_mag < {g_max:.2f}"
    )
    try:
        r = sess.get(GAIA_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL",
                                       "FORMAT": "csv", "QUERY": query}, timeout=120)
        r.raise_for_status()
        return int(float(list(csv.DictReader(io.StringIO(r.text)))[0]["n"]))
    except Exception as exc:
        LOGGER.warning("Gaia DR3 density query failed: %s", exc)
        return -1


def mast_ps1_image_count(
    ra_deg: float,
    dec_deg: float,
    radius_deg: float = 0.20,
    session: requests.Session | None = None,
) -> int:
    """Number of distinct public Pan-STARRS DR2 exposures overlapping a cone.

    Uses MAST VO TAP ``dbo.detection`` (which carries ``imageid`` and ICRS
    coordinates). A return value of -1 marks an unverified service response.
    """
    sess = session or requests.Session()
    query = (
        "SELECT COUNT(DISTINCT imageid) AS n FROM dbo.detection "
        "WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
        f"CIRCLE('ICRS',{ra_deg:.7f},{dec_deg:.7f},{radius_deg:.5f}))"
    )
    try:
        r = sess.get(MAST_PS1_TAP, params={"request": "doQuery", "lang": "ADQL",
                                           "format": "csv", "query": query}, timeout=120)
        r.raise_for_status()
        rows = list(csv.DictReader(io.StringIO(r.text)))
        if rows and "n" in rows[0]:
            return int(float(rows[0]["n"]))
    except Exception as exc:
        LOGGER.warning("MAST PS1 coverage query failed: %s", exc)
    return -1


def select_cadence_exposures(
    records: list[ObservationRecord],
    max_exposures: int = 15,
    min_nights: int = 4,
    min_pair_gap_min: float = 4.0,
    max_pair_gap_min: float = 90.0,
    target_per_night: int = 3,
) -> list[ObservationRecord]:
    """Select individual exposures with strong within-night triplets and multi-night span.

    A *nightly tracklet* needs at least 3 exposures on the same night separated
    by well-measurable intervals (4-90 min). Nights are therefore ranked by
    their best same-filter 3-exposure sequence; quality (infobits == 0, good
    seeing, deep maglimit) and temporal spread across the baseline break ties.
    No co-adding is performed; every selected record maps to one exposure.
    """
    if not records:
        return []
    by_night: dict[int, list[ObservationRecord]] = {}
    for r in records:
        night = int(math.floor(r.mid_exposure_mjd - 0.5))
        by_night.setdefault(night, []).append(r)

    def rec_quality(r: ObservationRecord) -> float:
        seeing = r.seeing if (r.seeing and r.seeing > 0) else 6.0
        maglimit = r.maglimit if (r.maglimit and np.isfinite(r.maglimit)) else 18.0
        penalty = 0.0 if r.infobits == 0 else 2.0 + min(r.infobits.bit_count(), 10) * 0.2
        return maglimit - 2.0 * seeing - 15.0 * (r.airmass - 1.0 if r.airmass else 0.0) - penalty

    night_info = []
    for night, recs in by_night.items():
        recs = sorted(recs, key=lambda r: r.mid_exposure_mjd)
        triplets = []
        for a_i, a in enumerate(recs):
            for b_i in range(a_i + 1, len(recs)):
                b = recs[b_i]
                g1 = (b.mid_exposure_mjd - a.mid_exposure_mjd) * 1440.0
                if not (min_pair_gap_min <= g1 <= max_pair_gap_min) or a.filtercode != b.filtercode:
                    continue
                for c in recs[b_i + 1:]:
                    g2 = (c.mid_exposure_mjd - b.mid_exposure_mjd) * 1440.0
                    if min_pair_gap_min <= g2 <= max_pair_gap_min and b.filtercode == c.filtercode:
                        q = rec_quality(a) + rec_quality(b) + rec_quality(c)
                        # Reward balanced spacing within the triplet.
                        q -= 0.5 * abs(g2 - g1) / 10.0
                        triplets.append((q, [a, b, c]))
        triplets.sort(key=lambda x: -x[0])
        night_info.append({
            "night": night, "recs": recs, "triplets": triplets,
            "quality": max([rec_quality(r) for r in recs], default=-99.0),
        })

    strong = [ni for ni in night_info if ni["triplets"]]
    if not strong:
        return sorted(records, key=lambda r: -rec_quality(r))[:max_exposures]
    strong.sort(key=lambda ni: ni["night"])
    chosen_nights: list[dict] = []
    if len(strong) >= min_nights:
        idxs = np.linspace(0, len(strong) - 1, min_nights).round().astype(int)
        chosen_nights = [strong[i] for i in idxs]
    for ni in sorted(strong, key=lambda x: -x["triplets"][0][0]):
        if ni not in chosen_nights:
            chosen_nights.append(ni)

    chosen: list[ObservationRecord] = []
    seen: set[str] = set()
    for ni in chosen_nights:
        take = target_per_night if len(chosen) + target_per_night <= max_exposures else max(0, max_exposures - len(chosen))
        if take <= 0:
            break
        seq = ni["triplets"][0][1][:take]
        for r in seq:
            if r.obsid not in seen:
                chosen.append(r)
                seen.add(r.obsid)
    for r in sorted(records, key=lambda x: -rec_quality(x)):
        if len(chosen) >= max_exposures:
            break
        if r.obsid not in seen:
            chosen.append(r)
            seen.add(r.obsid)
    return sorted(chosen, key=lambda r: r.mid_exposure_mjd)


def select_high_cadence_exposures(
    records: list[ObservationRecord],
    max_exposures: int = 21,
    max_nights: int = 7,
    min_gap_min: float = 3.0,
    max_gap_min: float = 90.0,
    cluster_days: float = 160.0,
) -> list[ObservationRecord]:
    """Select nights with 2-3 well-spaced same-filter exposures for orbit linking.

    Unlike uniform temporal spreading, this maximises the number of *usable*
    nightly 2/3-point arcs within a bounded time window so that cross-night
    orbit determination can link them into multi-night candidates.
    """
    if not records:
        return []
    by_night: dict[int, list[ObservationRecord]] = {}
    for r in records:
        by_night.setdefault(int(math.floor(r.mid_exposure_mjd - 0.5)), []).append(r)

    def quality(r: ObservationRecord) -> float:
        seeing = r.seeing if (r.seeing and r.seeing > 0) else 6.0
        maglim = r.maglimit if (r.maglimit and np.isfinite(r.maglimit)) else 18.0
        pen = 0.0 if r.infobits == 0 else 3.0
        return maglim - 2.0 * seeing - 10.0 * (r.airmass - 1.0 if r.airmass else 0.0) - pen

    night_scores = []
    for night, recs in by_night.items():
        recs = sorted(recs, key=lambda r: r.mid_exposure_mjd)
        triplets = []
        pairs = []
        for a_i, a in enumerate(recs):
            for b_i in range(a_i + 1, len(recs)):
                b = recs[b_i]
                g = (b.mid_exposure_mjd - a.mid_exposure_mjd) * 1440.0
                if not (min_gap_min <= g <= max_gap_min and a.filtercode == b.filtercode):
                    continue
                pairs.append((quality(a) + quality(b), [a, b]))
                for c in recs[b_i + 1:]:
                    g2 = (c.mid_exposure_mjd - b.mid_exposure_mjd) * 1440.0
                    if min_gap_min <= g2 <= max_gap_min and b.filtercode == c.filtercode:
                        triplets.append((quality(a) + quality(b) + quality(c), [a, b, c]))
        triplets.sort(key=lambda x: -x[0])
        pairs.sort(key=lambda x: -x[0])
        if triplets:
            night_scores.append({"night": night, "seq": triplets[0][1], "score": 3.0 + triplets[0][0] / 20.0})
        elif pairs:
            night_scores.append({"night": night, "seq": pairs[0][1], "score": 1.0 + pairs[0][0] / 20.0})
    if not night_scores:
        return sorted(records, key=lambda r: -quality(r))[:max_exposures]
    night_scores.sort(key=lambda ni: ni["night"])
    # Choose the densest time-clustered window of up to max_nights.
    best_window = None
    best_sum = -np.inf
    for start in range(len(night_scores)):
        total = 0.0
        for end in range(start, min(start + max_nights, len(night_scores))):
            if night_scores[end]["night"] - night_scores[start]["night"] > cluster_days:
                break
            total += night_scores[end]["score"]
            if total > best_sum:
                best_sum = total
                best_window = night_scores[start:end + 1]
    chosen: list[ObservationRecord] = []
    seen: set[str] = set()
    for ni in (best_window or []):
        for r in ni["seq"][:max(0, max_exposures - len(chosen))]:
            if r.obsid not in seen:
                chosen.append(r)
                seen.add(r.obsid)
    for r in sorted(records, key=lambda x: -quality(x)):
        if len(chosen) >= max_exposures:
            break
        if r.obsid not in seen:
            chosen.append(r)
            seen.add(r.obsid)
    return sorted(chosen, key=lambda r: r.mid_exposure_mjd)


def score_candidate_field(
    ra_deg: float,
    dec_deg: float,
    ecl_lon_deg: float,
    ecl_lat_deg: float,
    records: list[ObservationRecord],
    gaia_count: int | None = None,
    ps1_count: int | None = None,
    max_exposures: int = 15,
) -> FieldScore:
    """Compute all selection metrics and a transparent weighted score."""
    gal = SkyCoord(ra_deg * u.deg, dec_deg * u.deg, frame="icrs").galactic
    fs = FieldScore(
        ra_deg=ra_deg, dec_deg=dec_deg,
        ecliptic_lon_deg=ecl_lon_deg, ecliptic_lat_deg=ecl_lat_deg,
        galactic_lat_deg=float(gal.b.deg),
    )
    fs.n_exposures_grid = len(records)
    if not records:
        return fs
    groups: dict[tuple[int, int, int], list[ObservationRecord]] = {}
    for r in records:
        groups.setdefault((r.field, r.ccdid, r.qid), []).append(r)
    key, sub = max(groups.items(), key=lambda kv: len(kv[1]))
    field, ccd, qid = key
    fs.dominant_subfield = f"{field:06d}/c{ccd:02d}/q{qid}"
    fs.cutout_ra_deg = float(np.median([r.crval1 for r in sub]))
    fs.cutout_dec_deg = float(np.median([r.crval2 for r in sub]))
    fs.n_exposures_subfield = len(sub)

    mjds = np.array([r.mid_exposure_mjd for r in sub])
    nights = np.floor(mjds - 0.5).astype(int)
    night_counts = np.unique(nights, return_counts=True)[1]
    seeing = np.array([r.seeing for r in sub if r.seeing and r.seeing > 0], dtype=float)
    maglim = np.array([r.maglimit for r in sub if r.maglimit and np.isfinite(r.maglimit)], dtype=float)
    airmass = np.array([r.airmass for r in sub if r.airmass and np.isfinite(r.airmass)], dtype=float)
    moon = np.array([r.moonillf for r in sub if r.moonillf is not None and np.isfinite(r.moonillf)], dtype=float)

    fs.n_nights = int(len(np.unique(nights)))
    fs.n_nights_multi_exp = int(np.count_nonzero(night_counts >= 2))
    fs.baseline_days = float(mjds.max() - mjds.min())
    fs.median_seeing_arcsec = float(np.median(seeing)) if len(seeing) else float("nan")
    fs.p80_seeing_arcsec = float(np.percentile(seeing, 80)) if len(seeing) else float("nan")
    fs.median_maglimit = float(np.median(maglim)) if len(maglim) else float("nan")
    fs.median_airmass = float(np.median(airmass)) if len(airmass) else float("nan")
    fs.median_moon_illf = float(np.median(moon)) if len(moon) else float("nan")
    fs.frac_infobits_zero = float(np.mean([r.infobits == 0 for r in sub]))
    fs.gaia_g20_025deg = float(gaia_count) if (gaia_count is not None and gaia_count >= 0) else float("nan")
    fs.ps1_coverage_images = int(ps1_count) if ps1_count is not None else -1
    fs.independent_survey_ok = bool(
        dec_deg > -25.0 and abs(fs.galactic_lat_deg) > 8.0
        and (ps1_count is None or ps1_count > 0)
    )
    fs.selected_exposure_obsids = [r.obsid for r in select_cadence_exposures(sub, max_exposures=max_exposures)]

    # Transparent component scores, each clipped to [0, 1].
    n = fs.n_exposures_subfield
    q_seeing = 1.0 - np.clip((fs.median_seeing_arcsec - 1.5) / 3.5, 0.0, 1.0)
    q_infobits = fs.frac_infobits_zero
    q_airmass = 1.0 - np.clip((fs.median_airmass - 1.05) / 0.65, 0.0, 1.0)
    fs.quality_score = float(0.45 * q_seeing + 0.35 * q_infobits + 0.20 * q_airmass)
    fs.cadence_score = float(
        0.35 * np.clip(n / 80.0, 0, 1)
        + 0.25 * np.clip(fs.n_nights / 15.0, 0, 1)
        + 0.20 * np.clip(fs.n_nights_multi_exp / 8.0, 0, 1)
        + 0.20 * np.clip(fs.baseline_days / 400.0, 0, 1)
    )
    fs.depth_score = float(np.clip((fs.median_maglimit - 19.0) / 2.5, 0, 1))
    # Lower Gaia G<20 counts in 0.25 deg => cleaner difference images.
    density = fs.gaia_g20_025deg if np.isfinite(fs.gaia_g20_025deg) else 1200.0
    fs.crowding_score = float(np.clip(1.0 - (density - 100.0) / 2200.0, 0, 1))
    fs.independent_score = float(
        0.5 * (1.0 if dec_deg > -25.0 else 0.0)
        + 0.5 * (1.0 if fs.independent_survey_ok else 0.0)
    )
    fs.total_score = float(
        0.30 * fs.cadence_score
        + 0.25 * fs.quality_score
        + 0.15 * fs.depth_score
        + 0.15 * fs.crowding_score
        + 0.15 * fs.independent_score
    )

    reasons = [
        f"subfield {fs.dominant_subfield}: {n} exposures across {fs.n_nights} nights "
        f"({fs.n_nights_multi_exp} with >=2 exposures), baseline {fs.baseline_days:.0f} d",
        f"median seeing {fs.median_seeing_arcsec:.2f}\", maglimit {fs.median_maglimit:.2f}, "
        f"airmass {fs.median_airmass:.2f}, infobits=0 fraction {fs.frac_infobits_zero:.2f}",
    ]
    if np.isfinite(fs.gaia_g20_025deg):
        reasons.append(f"Gaia DR3 G<20 sources in 0.25 deg: {int(fs.gaia_g20_025deg)}")
    if ps1_count is not None and ps1_count >= 0:
        reasons.append(f"MAST PS1 images at field: {ps1_count}; independent coverage={fs.independent_survey_ok}")
    fs.reasons = reasons
    return fs


def angular_sep_deg(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    c1 = SkyCoord(ra1 * u.deg, dec1 * u.deg, frame="icrs")
    c2 = SkyCoord(ra2 * u.deg, dec2 * u.deg, frame="icrs")
    return float(c1.separation(c2).deg)


def greedy_select(
    fields: list[FieldScore], n_select: int = 15, min_sep_deg: float = 5.0
) -> list[FieldScore]:
    """Select top-ranked fields subject to a minimum on-sky separation."""
    ordered = sorted(fields, key=lambda f: -f.total_score)
    chosen: list[FieldScore] = []
    for f in ordered:
        if f.n_exposures_subfield < 8 or f.n_nights < 3 or f.n_nights_multi_exp < 2:
            continue
        if any(angular_sep_deg(f.ra_deg, f.dec_deg, c.ra_deg, c.dec_deg) < min_sep_deg for c in chosen):
            continue
        f.rank = len(chosen) + 1
        chosen.append(f)
        if len(chosen) >= n_select:
            break
    return chosen


def save_catalogue(fields: list[FieldScore], path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "experiment_id": "NYENYEZI-002",
        "phase": 1,
        "generated_utc": utc_now_iso(),
        "field_count": len(fields),
        "fields": [f.to_dict() for f in fields],
    }
    with path.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, default=str)
