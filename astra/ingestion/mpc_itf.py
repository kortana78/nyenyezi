"""Resumable, range-parallel downloader and parser for the MPC Isolated
Tracklet File (ITF).

The ITF (~129 MB gzip) contains 80-column MPC1992 observation records of
isolated tracklets that cannot yet be linked to a known orbit. Downloading
it with many small HTTP Range requests makes the transfer robust against
the MPC server's low single-stream bandwidth and against disconnects:
each chunk is verified against its byte count and stored independently, so
an interrupted run resumes without re-fetching completed chunks.

Provenance: every successful download writes a companion ``.provenance.json``
with source URL, HTTP ETag/Last-Modified, byte size, SHA-256 and UTC time.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import logging
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

LOGGER = logging.getLogger(__name__)
ITF_URL = "https://minorplanetcenter.net/iau/ITF/itf.txt.gz"
CHUNK_SIZE = 2 * 1024 * 1024
_MONTH_START_JD: dict[tuple[int, int], float] = {}


def _head(url: str, timeout: float = 45.0) -> dict[str, str]:
    r = requests.head(url, timeout=timeout, allow_redirects=True)
    r.raise_for_status()
    return dict(r.headers)


def download_itf(
    target: str | Path = "data/raw/mpc/itf.txt.gz",
    url: str = ITF_URL,
    chunk_size: int = CHUNK_SIZE,
    workers: int = 8,
    max_retries: int = 6,
    request_timeout: tuple[float, float] = (20.0, 180.0),
) -> dict[str, Any]:
    """Download the ITF with resumable verified range chunks."""
    target = Path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    part_dir = target.parent / f".{target.name}.chunks"
    part_dir.mkdir(parents=True, exist_ok=True)
    headers = _head(url)
    total = int(headers.get("Content-Length", "0"))
    if total <= 0:
        raise RuntimeError("ITF HEAD did not report Content-Length")
    ranges = [(start, min(start + chunk_size, total) - 1)
              for start in range(0, total, chunk_size)]

    def fetch(idx: int, lo: int, hi: int) -> tuple[int, Path]:
        part = part_dir / f"{idx:05d}.part"
        expected = hi - lo + 1
        if part.exists() and part.stat().st_size == expected:
            return idx, part
        last_exc: Exception | None = None
        for attempt in range(max_retries):
            try:
                r = requests.get(
                    url,
                    headers={"Range": f"bytes={lo}-{hi}"},
                    timeout=request_timeout,
                )
                r.raise_for_status()
                if r.status_code != 206 or len(r.content) != expected:
                    raise IOError(f"chunk {idx}: got {r.status_code}, "
                                  f"{len(r.content)}/{expected} bytes")
                tmp = part.with_suffix(".tmp")
                tmp.write_bytes(r.content)
                tmp.replace(part)
                return idx, part
            except Exception as exc:  # noqa: BLE001 - network retry
                last_exc = exc
                LOGGER.warning("ITF chunk %d attempt %d failed: %s", idx, attempt + 1, exc)
                time.sleep(min(2 ** attempt, 20.0))
        raise RuntimeError(f"ITF chunk {idx} failed permanently: {last_exc}")

    todo = [(i, lo, hi) for i, (lo, hi) in enumerate(ranges)]
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(fetch, i, lo, hi) for i, (lo, hi) in enumerate(ranges)
                if not ((part_dir / f"{i:05d}.part").exists()
                        and (part_dir / f"{i:05d}.part").stat().st_size == hi - lo + 1)]
        for n, fut in enumerate(as_completed(futs), 1):
            fut.result()
            if n % 50 == 0 or n == len(futs):
                LOGGER.info("ITF chunks: %d/%d complete", n, len(futs))

    sha = hashlib.sha256()
    with target.open("wb") as out:
        for i, _ in enumerate(ranges):
            data = (part_dir / f"{i:05d}.part").read_bytes()
            sha.update(data)
            out.write(data)
    if target.stat().st_size != total:
        raise IOError("ITF reassembly size mismatch")
    # Verify gzip stream integrity and count observation lines.
    n_lines = 0
    with gzip.open(target, "rt", encoding="ascii", errors="replace") as fh:
        for _ in fh:
            n_lines += 1
    prov = {
        "source": url,
        "etag": headers.get("ETag"),
        "last_modified": headers.get("Last-Modified"),
        "size_bytes": total,
        "sha256": sha.hexdigest(),
        "n_lines": n_lines,
        "chunk_size": chunk_size,
        "n_chunks": len(ranges),
        "downloaded_utc": datetime.now(timezone.utc).isoformat(),
        "local_path": str(target),
    }
    (target.parent / f"{target.name}.provenance.json").write_text(
        json.dumps(prov, indent=2), encoding="utf-8"
    )
    LOGGER.info("ITF complete: %d bytes, %d lines, sha256=%s",
                total, n_lines, sha.hexdigest()[:16])
    return prov


def parse_obs80_line(line: str) -> dict[str, Any] | None:
    """Parse one MPC1992 optical 80-column observation record from the ITF.

    Column layout (1-based, MPC OpticalObs.html):
      1-12   packed minor-planet designation / ITF temporary designation
      13     discovery asterisk
      14     Note 1 (program/observer code)
      15     Note 2 (C=CCD, B=CMOS, ...)
      16-32  date 'YYYY MM DD.ddddd[d]' (UTC mid-exposure)
      33-44  RA  'HH MM SS.ddd' (J2000)
      45-56  Dec 'sDD MM SS.dd' (J2000)
      66-71  magnitude + band
      78-80  observatory code
    """
    if len(line) < 80 or not line[:12].strip():
        return None
    try:
        year = int(line[15:19])
        month = int(line[20:22])
        day = float(line[23:32])
        hh = int(line[32:34]); mm = int(line[35:37]); ss = float(line[38:44])
        ra_deg = 15.0 * (hh + mm / 60.0 + ss / 3600.0)
        if line[44] not in "+-":
            return None
        sign = 1 if line[44] == "+" else -1
        dd = int(line[45:47]); dmm = int(line[48:50]); dss = float(line[51:56])
        dec_deg = sign * (dd + dmm / 60.0 + dss / 3600.0)
    except ValueError:
        return None
    # Julian date from calendar date (decimal day, UTC), anchored on the
    # exact month-start JD (avoids Gregorian formula drifts).
    from astropy.time import Time
    global _MONTH_START_JD
    key = (year, month)
    if key not in _MONTH_START_JD:
        _MONTH_START_JD[key] = float(
            Time(f"{year:04d}-{month:02d}-01T00:00:00", scale="utc").jd
        )
    jd = _MONTH_START_JD[key] + (day - 1.0)
    mag = None
    mag_raw = line[65:70].strip()
    if mag_raw:
        try:
            mag = float(mag_raw)
        except ValueError:
            mag = None
    return {
        "packed_desig": line[:12].strip(),
        "discovery_asterisk": line[12:13].strip(),
        "note1": line[13:14].strip(),
        "obs_type": line[14:15].strip(),
        "year": year, "month": month, "day": day, "jd": jd,
        "ra_deg": ra_deg, "dec_deg": dec_deg,
        "mag": mag, "mag_band": line[70:71].strip(),
        "obscode": line[77:80].strip(),
        "raw": line.rstrip("\r\n"),
    }


def parse_itf(target: str | Path = "data/raw/mpc/itf.txt.gz") -> list[dict[str, Any]]:
    """Parse every obs80 observation record in the ITF."""
    out: list[dict[str, Any]] = []
    with gzip.open(target, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            rec = parse_obs80_line(line)
            if rec is not None:
                out.append(rec)
    return out


def group_tracklets(records: list[dict[str, Any]], max_gap_days: float = 0.5) -> dict[str, list[dict[str, Any]]]:
    """Group ITF observations into same-night tracklets by designation+obscode+night."""
    groups: dict[tuple[str, str, int], list[dict[str, Any]]] = {}
    for r in records:
        key = (r["packed_desig"], r["obscode"], r["year"] * 10000 + r["month"] * 100 + int(r["day"]))
        groups.setdefault(key, []).append(r)
    out: dict[str, list[dict[str, Any]]] = {}
    for (desig, obscode, _), rows in groups.items():
        rows.sort(key=lambda x: x["jd"])
        tid = f"{desig.strip().replace(' ', '')}_{obscode}_{int(rows[0]['jd'])}"
        # Split on large time gaps just in case.
        chunk = [rows[0]]
        for row in rows[1:]:
            if row["jd"] - chunk[-1]["jd"] > max_gap_days:
                out[f"{tid}_{len(out)}"] = chunk
                chunk = [row]
            else:
                chunk.append(row)
        out[f"{tid}_{len(out)}"] = chunk
    return out
