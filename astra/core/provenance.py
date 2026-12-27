"""Provenance tracking for observations, files and processing steps.

Every FITS file and derived product is registered in a JSON data manifest with
its source URL, acquisition UTC time, SHA-256 digest, and processing chain.
No result is considered scientifically usable without an unbroken provenance
chain back to the public archive record.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256_file(path: str | Path, chunk_size: int = 1 << 20) -> str:
    """Compute the SHA-256 digest of a file without loading it into memory."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


@dataclass
class ObservationRecord:
    """Archive metadata for a single ZTF science-image quadrant.

    Field names mirror the IRSA ``ztf_current_meta_sci`` / IBE metadata columns.
    """

    filefracday: str
    field: int
    ccdid: int
    qid: int
    filtercode: str
    imgtypecode: str
    obsdate: str
    obsjd: float
    exptime: float
    ra: float
    dec: float
    crval1: float
    crval2: float
    crpix1: float
    crpix2: float
    cd11: float
    cd12: float
    cd21: float
    cd22: float
    infobits: int
    seeing: float | None = None
    airmass: float | None = None
    maglimit: float | None = None
    moonillf: float | None = None
    moonesb: float | None = None
    ipac_pub_date: str = ""
    nid: int | None = None
    expid: int | None = None
    pid: int | None = None
    source_url: str = ""
    products: dict[str, str] = field(default_factory=dict)

    @property
    def obsid(self) -> str:
        """Stable archive identifier for this science exposure."""
        return (
            f"ztf_{self.filefracday}_{self.field:06d}_{self.filtercode}"
            f"_c{self.ccdid:02d}_o_q{self.qid}"
        )

    @property
    def mid_exposure_mjd(self) -> float:
        """Mid-exposure MJD.

        ZTF ``obsjd`` / ``obsdate`` refer to the *start* of the exposure
        (ZTF DR24 documentation, section 9). Ephemerides must be evaluated at
        mid-exposure: OBSJD + EXPTIME / (2 * 86400).
        """
        return self.obsjd - 2400000.5 + self.exptime / (2.0 * 86400.0)

    @property
    def mid_exposure_jd(self) -> float:
        return self.obsjd + self.exptime / (2.0 * 86400.0)

    @classmethod
    def from_metadata_row(cls, row: dict[str, Any], source_url: str = "") -> "ObservationRecord":
        """Construct a record from an IRSA metadata table row."""
        str_fields = {k: str(row[k]).strip() for k in ("filefracday", "filtercode", "imgtypecode", "obsdate")}
        int_fields = {
            k: int(float(row[k]))
            for k in ("field", "ccdid", "qid", "infobits")
        }
        float_fields = {
            k: float(row[k])
            for k in (
                "obsjd", "exptime", "ra", "dec", "crval1", "crval2",
                "crpix1", "crpix2", "cd11", "cd12", "cd21", "cd22",
            )
        }
        opt = {}
        for k in ("seeing", "airmass", "maglimit", "moonillf", "moonesb"):
            val = row.get(k)
            opt[k] = None if val in (None, "", "null") else float(val)
        for k in ("pid", "nid", "expid"):
            val = row.get(k)
            opt[k] = None if val in (None, "", "null") else int(float(val))
        pub = str(row.get("ipac_pub_date", "") or "").strip()
        return cls(
            **str_fields, **int_fields, **float_fields, **opt,
            ipac_pub_date=pub, source_url=source_url,
        )

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["obsid"] = self.obsid
        d["mid_exposure_mjd"] = self.mid_exposure_mjd
        d["mid_exposure_jd"] = self.mid_exposure_jd
        return d


@dataclass
class FileProvenance:
    """Record of one downloaded or derived file."""

    obsid: str
    product: str
    local_path: str
    url: str
    sha256: str
    size_bytes: int
    acquired_utc: str
    archive_metadata: dict[str, Any] = field(default_factory=dict)


class DataManifest:
    """Append-only JSON manifest of files and provenance."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.records: list[dict[str, Any]] = []
        if self.path.exists():
            with self.path.open("r", encoding="utf-8") as fh:
                payload = json.load(fh)
            self.records = payload.get("records", []) if isinstance(payload, dict) else []

    def add_file(
        self,
        obsid: str,
        product: str,
        local_path: str | Path,
        url: str,
        archive_metadata: dict[str, Any] | None = None,
    ) -> FileProvenance:
        p = Path(local_path)
        rec = FileProvenance(
            obsid=obsid,
            product=product,
            local_path=str(p.resolve()),
            url=url,
            sha256=sha256_file(p),
            size_bytes=p.stat().st_size,
            acquired_utc=utc_now_iso(),
            archive_metadata=archive_metadata or {},
        )
        self.records.append(asdict(rec))
        return rec

    def save(self) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "schema_version": "1.0",
            "project": "NYENYEZI",
            "generated_utc": utc_now_iso(),
            "record_count": len(self.records),
            "records": self.records,
        }
        tmp = self.path.with_suffix(self.path.suffix + ".tmp")
        with tmp.open("w", encoding="utf-8") as fh:
            json.dump(payload, fh, indent=2)
        tmp.replace(self.path)

    def find(self, obsid: str, product: str | None = None) -> list[dict[str, Any]]:
        return [
            r for r in self.records
            if r["obsid"] == obsid and (product is None or r["product"] == product)
        ]
