"""Retrieve public ZTF science-image cutouts and metadata from IRSA.

Archive documentation:
  - https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html
  - https://irsa.ipac.caltech.edu/docs/program_interface/ztf_metadata.html
  - ZSDS Explanatory Supplement v5.0 (Masci et al.), sections 7-10.

Only the public (non-proprietary) ZTF archive is accessed. Every download is
registered in a :class:`~astra.core.provenance.DataManifest` with its source
URL and SHA-256 digest. If a transfer is interrupted, the partial ``.part``
file is retained so subsequent runs can resume from the recorded byte offset.
"""

from __future__ import annotations

import csv
import io
import json
import logging
import threading
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

import requests

from astra.core.provenance import DataManifest, ObservationRecord, utc_now_iso

LOGGER = logging.getLogger(__name__)

IBE_SEARCH_BASE = "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci"
IBE_DATA_BASE = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci"

METADATA_COLUMNS = [
    "field", "ccdid", "qid", "rcid", "fid", "filtercode",
    "pid", "nid", "expid", "obsdate", "obsjd", "exptime", "filefracday",
    "imgtypecode", "infobits", "seeing", "airmass", "maglimit",
    "moonillf", "moonesb", "ipac_pub_date",
    "crpix1", "crpix2", "crval1", "crval2", "cd11", "cd12", "cd21", "cd22",
    "ra", "dec",
]


class IngestionError(RuntimeError):
    """Raised when archive metadata or file retrieval fails persistently."""


@dataclass
class DownloadResult:
    obsid: str
    product: str
    path: Path
    url: str
    bytes_downloaded: int
    cached: bool
    error: str | None = None


def build_metadata_url(
    ra_deg: float,
    dec_deg: float,
    obsjd_min: float,
    obsjd_max: float,
    max_infobits: int = 33554432,
    columns: Iterable[str] = METADATA_COLUMNS,
) -> str:
    """Construct an IRSA IBE metadata query URL for a fixed sky position.

    ``POS`` is a point (``SIZE`` defaults to zero), so only images containing
    the requested ICRS coordinate are returned. The time and INFOBITS
    constraints keep the server-side query small and fast.
    """
    where = (
        f"obsjd>{obsjd_min:.8f} AND obsjd<{obsjd_max:.8f} "
        f"AND infobits<{max_infobits}"
    )
    params = {
        "POS": f"{ra_deg:.7f},{dec_deg:.7f}",
        "WHERE": where,
        "COLUMNS": ",".join(columns),
        "ct": "csv",
    }
    from urllib.parse import urlencode
    return IBE_SEARCH_BASE + "?" + urlencode(params)


def product_url(
    record: ObservationRecord,
    suffix: str = "sciimg.fits",
    center: tuple[float, float] | None = None,
    size_arcsec: float | None = None,
    gzip: bool = False,
) -> str:
    """Build the IRSA archive URL for a ZTF data product or sky cutout.

    Parameters
    ----------
    record :
        Archive metadata record.
    suffix :
        One of ``sciimg.fits``, ``mskimg.fits``, ``psfcat.fits``, ``sexcat.fits``.
    center :
        Optional ICRS ``(ra, dec)`` center for a server-side image cutout. The
        returned FITS header retains the *original* detector WCS, so the cutout
        is astrometrically identical to the full quadrant.
    size_arcsec :
        Cutout width/height in arcseconds.
    gzip :
        Whether IRSA should gzip the response. Default False for direct FITS.
    """
    ffd = record.filefracday
    year, month_day, fracday = ffd[:4], ffd[4:8], ffd[8:14]
    filename = (
        f"ztf_{ffd}_{record.field:06d}_{record.filtercode}"
        f"_c{record.ccdid:02d}_{record.imgtypecode}_q{record.qid}_{suffix}"
    )
    url = f"{IBE_DATA_BASE}/{year}/{month_day}/{fracday}/{filename}"
    opts: list[str] = []
    if center is not None:
        opts.append(f"center={center[0]:.7f},{center[1]:.7f}")
    if size_arcsec is not None:
        opts.append(f"size={size_arcsec:g}arcsec")
    opts.append(f"gzip={'true' if gzip else 'false'}")
    return url + "?" + "&".join(opts)


class ZTFIngestor:
    """Query ZTF metadata and download public FITS cutouts with provenance."""

    def __init__(
        self,
        raw_dir: str | Path,
        manifest_path: str | Path | None = None,
        timeout: tuple[float, float] = (15.0, 120.0),
        max_retries: int = 5,
        backoff_base_s: float = 2.0,
        min_request_interval_s: float = 0.5,
        session: requests.Session | None = None,
    ):
        self.raw_dir = Path(raw_dir)
        self.raw_dir.mkdir(parents=True, exist_ok=True)
        self.manifest = DataManifest(manifest_path or self.raw_dir / "manifest.json")
        self.timeout = timeout
        self.max_retries = max_retries
        self.backoff_base_s = backoff_base_s
        self.min_request_interval_s = min_request_interval_s
        self.session = session or requests.Session()
        self._last_request_t = 0.0
        self.error_log: list[dict[str, Any]] = []
        self._lock = threading.Lock()

    def _throttle(self) -> None:
        dt = time.monotonic() - self._last_request_t
        if dt < self.min_request_interval_s:
            time.sleep(self.min_request_interval_s - dt)
        self._last_request_t = time.monotonic()

    def _get(self, url: str, stream: bool = False) -> requests.Response:
        last_exc: Exception | None = None
        for attempt in range(1, self.max_retries + 1):
            self._throttle()
            try:
                resp = self.session.get(url, timeout=self.timeout, stream=stream)
                if resp.status_code == 200:
                    return resp
                # Do not retry client-side query errors (4xx except 429/408).
                if 400 <= resp.status_code < 500 and resp.status_code not in (408, 429):
                    raise IngestionError(
                        f"HTTP {resp.status_code} for {url[:160]}: {resp.text[:400]}"
                    )
                last_exc = IngestionError(f"HTTP {resp.status_code} for {url[:160]}")
            except (requests.RequestException, IngestionError) as exc:
                last_exc = exc
                LOGGER.warning("Attempt %d/%d failed: %s", attempt, self.max_retries, exc)
            if attempt < self.max_retries:
                time.sleep(self.backoff_base_s ** attempt)
        raise IngestionError(f"Failed after {self.max_retries} attempts: {last_exc}")

    def query_metadata(
        self,
        ra_deg: float,
        dec_deg: float,
        obsjd_min: float,
        obsjd_max: float,
        max_infobits: int = 33554432,
    ) -> list[ObservationRecord]:
        """Query IRSA for public science exposures covering a fixed position."""
        url = build_metadata_url(ra_deg, dec_deg, obsjd_min, obsjd_max, max_infobits)
        resp = self._get(url)
        text = resp.text.strip()
        if not text or text.startswith("<?xml"):
            raise IngestionError(f"Unexpected metadata response: {text[:400]}")
        reader = csv.DictReader(io.StringIO(text))
        rows = list(reader)
        records: list[ObservationRecord] = []
        for row in rows:
            try:
                rec = ObservationRecord.from_metadata_row(row, source_url=url)
                if rec.imgtypecode == "o":
                    records.append(rec)
            except (KeyError, ValueError, TypeError) as exc:
                LOGGER.warning("Skipping malformed metadata row: %s (%s)", row, exc)
        records.sort(key=lambda r: r.obsjd)
        LOGGER.info("Retrieved %d public ZTF science exposures", len(records))
        return records

    def download_product(
        self,
        record: ObservationRecord,
        suffix: str = "sciimg.fits",
        center: tuple[float, float] | None = None,
        size_arcsec: float | None = None,
        overwrite: bool = False,
    ) -> DownloadResult:
        """Download one FITS product with resume, retries and manifest logging."""
        url = product_url(record, suffix, center=center, size_arcsec=size_arcsec)
        target = self.raw_dir / f"{record.obsid}_{suffix}"
        existing = self.manifest.find(record.obsid, suffix)
        if target.exists() and existing and not overwrite:
            return DownloadResult(record.obsid, suffix, target, url, target.stat().st_size, True)

        part = target.with_suffix(target.suffix + ".part")
        resume_from = part.stat().st_size if (part.exists() and not overwrite) else 0
        headers = {"Range": f"bytes={resume_from}-"} if resume_from > 0 else {}
        last_exc: Exception | None = None
        try:
            for attempt in range(1, self.max_retries + 1):
                try:
                    self._throttle()
                    resp = self.session.get(url, headers=headers, timeout=self.timeout, stream=True)
                    # IRSA may ignore Range; accept 200 and restart from byte 0.
                    mode = "ab" if (resp.status_code == 206 and resume_from > 0) else "wb"
                    if 400 <= resp.status_code < 500 and resp.status_code not in (408, 429):
                        raise IngestionError(f"HTTP {resp.status_code} for {url[:160]}")
                    if resp.status_code not in (200, 206):
                        raise IngestionError(f"HTTP {resp.status_code} for {url[:160]}")
                    resume_from = part.stat().st_size if (part.exists() and mode == "ab") else 0
                    written = resume_from if mode == "ab" else 0
                    with part.open(mode) as fh:
                        for chunk in resp.iter_content(chunk_size=1 << 16):
                            if chunk:
                                fh.write(chunk)
                                written += len(chunk)
                    expected = resp.headers.get("Content-Length")
                    if expected is not None and int(expected) != written:
                        raise IOError(f"truncated transfer: {written}/{expected} bytes")
                    if written < 2880 or written % 2880 != 0:
                        raise IOError(f"invalid FITS size: {written} bytes")
                    part.replace(target)
                    with self._lock:
                        self.manifest.add_file(
                            record.obsid, suffix, target, url, archive_metadata=record.to_dict()
                        )
                        self.manifest.save()
                    return DownloadResult(record.obsid, suffix, target, url, written, False)
                except (requests.RequestException, IngestionError, OSError) as exc:
                    last_exc = exc
                    if isinstance(exc, IngestionError) and "HTTP 4" in str(exc) and "HTTP 429" not in str(exc) and "HTTP 408" not in str(exc):
                        raise
                    LOGGER.warning("Download attempt %d/%d for %s %s: %s",
                                   attempt, self.max_retries, record.obsid, suffix, exc)
                    if attempt < self.max_retries:
                        time.sleep(min(self.backoff_base_s ** attempt, 30.0))
            raise IngestionError(str(last_exc))
        except (requests.RequestException, IngestionError, OSError) as exc:
            entry = {
                "utc": utc_now_iso(),
                "obsid": record.obsid,
                "product": suffix,
                "url": url,
                "error": str(exc),
                "partial_bytes": part.stat().st_size if part.exists() else 0,
            }
            with self._lock:
                self.error_log.append(entry)
                self._write_error_log()
            raise IngestionError(str(exc)) from exc

    def _write_error_log(self) -> None:
        path = self.raw_dir / "ingestion_errors.jsonl"
        with path.open("a", encoding="utf-8") as fh:
            for entry in self.error_log[len(self.error_log) - 1:]:
                fh.write(json.dumps(entry) + "\n")

    def ingest_field(
        self,
        ra_deg: float,
        dec_deg: float,
        obsjd_min: float,
        obsjd_max: float,
        max_infobits: int = 33554432,
        cutout_size_arcsec: float = 900.0,
        products: Iterable[str] = ("sciimg.fits", "mskimg.fits"),
        max_exposures: int | None = None,
    ) -> tuple[list[ObservationRecord], list[DownloadResult]]:
        """Run the full metadata query and cutout download for one sky field."""
        records = self.query_metadata(ra_deg, dec_deg, obsjd_min, obsjd_max, max_infobits)
        if max_exposures is not None:
            records = records[:max_exposures]
        center = (ra_deg, dec_deg)
        results: list[DownloadResult] = []
        for rec in records:
            for suffix in products:
                try:
                    result = self.download_product(
                        rec, suffix=suffix, center=center, size_arcsec=cutout_size_arcsec
                    )
                    results.append(result)
                    LOGGER.info(
                        "%s %s: %d bytes (%s)",
                        rec.obsid, suffix, result.bytes_downloaded,
                        "cached" if result.cached else "downloaded",
                    )
                except IngestionError as exc:
                    LOGGER.error("Skipping %s %s: %s", rec.obsid, suffix, exc)
        self._save_metadata_catalog(records)
        return records, results

    def _save_metadata_catalog(self, records: list[ObservationRecord]) -> None:
        path = self.raw_dir / "metadata_catalog.json"
        with path.open("w", encoding="utf-8") as fh:
            json.dump([r.to_dict() for r in records], fh, indent=2)
