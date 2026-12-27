"""NYENYEZI-003 Priority 1: complete ZTF fields 09-15, recover failed
downloads, preserve provenance, and emit a complete search-coverage report.

Usage:
    python scripts_nyenyezi003_complete_campaign.py --fields 9-15 --max-exposures 15
"""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
from typing import Any

import numpy as np

from astra.core.provenance import ObservationRecord, sha256_file
from astra.ingestion.ztf import IngestionError, ZTFIngestor
from astra.ingestion.ztf_field import ingest_and_extract_field
from astra.selection.field_selection import select_high_cadence_exposures

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
LOGGER = logging.getLogger(__name__)
CATALOGUE = Path("results/NYENYEZI-002/search_field_catalogue.json")
RAW = Path("data/raw/nyenyezi002")
PROC = Path("data/processed/nyenyezi002")
RESULTS = Path("results/NYENYEZI-002")


def parse_range(spec: str) -> set[int]:
    out: set[int] = set()
    for part in spec.split(","):
        part = part.strip()
        if "-" in part:
            a, b = part.split("-")
            out.update(range(int(a), int(b) + 1))
        elif part:
            out.add(int(part))
    return out


def recover_partial_downloads(raw_dir: Path, ingestor: ZTFIngestor,
                              center: tuple[float, float], size_arcsec: float) -> dict[str, Any]:
    """Resume every previously failed download still represented by a .part file."""
    err_log = raw_dir / "ingestion_errors.jsonl"
    manifest = json.loads((raw_dir / "manifest.json").read_text(encoding="utf-8")) \
        if (raw_dir / "manifest.json").exists() else {"records": []}
    meta_by_obsid = {
        e.get("obsid"): e.get("archive_metadata")
        for e in manifest.get("records", [])
        if e.get("archive_metadata")
    }
    failed = []
    if err_log.exists():
        for line in err_log.read_text(encoding="utf-8").splitlines():
            if line.strip():
                failed.append(json.loads(line))
    # Every .part file that is not in the manifest marks an incomplete product.
    parts = sorted(raw_dir.glob("*.part"))
    targets: dict[tuple[str, str], dict[str, Any]] = {}
    for p in parts:
        name = p.name[:-len(".part")]
        for suffix in ("sciimg.fits", "mskimg.fits", "scimrefdiffimg.fits.fz"):
            if name.endswith("_" + suffix):
                obsid = name[:-(len(suffix) + 1)]
                targets[(obsid, suffix)] = {"obsid": obsid, "product": suffix}
    # Also include failed log entries even if .part was lost (0 bytes).
    for entry in failed:
        key = (entry.get("obsid"), entry.get("product"))
        targets.setdefault(key, entry)

    recovered, still_failed = [], []
    for (obsid, suffix), entry in sorted(targets.items(), key=lambda kv: str(kv[0])):
        target = raw_dir / f"{obsid}_{suffix}"
        if target.exists() and any(r.get("obsid") == obsid and r.get("product") == suffix
                                   for r in manifest.get("records", [])):
            continue
        meta = meta_by_obsid.get(obsid)
        if not meta:
            still_failed.append({"obsid": obsid, "product": suffix,
                                 "error": "no archive metadata for recovery"})
            continue
        try:
            rec = ObservationRecord.from_metadata_row(meta, meta.get("source_url", ""))
            res = ingestor.download_product(rec, suffix=suffix, center=center,
                                            size_arcsec=size_arcsec)
            recovered.append({"obsid": obsid, "product": suffix,
                              "bytes": res.bytes_downloaded, "cached": res.cached})
            LOGGER.info("Recovered %s %s (%d bytes)", obsid, suffix, res.bytes_downloaded)
        except (IngestionError, Exception) as exc:  # noqa: BLE001
            still_failed.append({"obsid": obsid, "product": suffix, "error": str(exc)})
            LOGGER.warning("Recovery failed for %s %s: %s", obsid, suffix, exc)
    return {"attempted": len(targets), "recovered": recovered, "still_failed": still_failed}


def cadence_cluster_report(records: list[Any]) -> dict[str, Any]:
    """Describe high-cadence same-night observation clusters."""
    by_night: dict[int, list[Any]] = {}
    for r in records:
        by_night.setdefault(int(np.floor(r.mid_exposure_mjd - 0.5)), []).append(r)
    triplets, pairs = [], []
    for night, recs in sorted(by_night.items()):
        recs = sorted(recs, key=lambda r: r.mid_exposure_mjd)
        trip = []
        pair = []
        for i, a in enumerate(recs):
            for j in range(i + 1, len(recs)):
                b = recs[j]
                gap = (b.mid_exposure_mjd - a.mid_exposure_mjd) * 1440.0
                if 3.0 <= gap <= 90.0 and a.filtercode == b.filtercode:
                    pair.append((gap, a, b))
                    for c in recs[j + 1:]:
                        gap2 = (c.mid_exposure_mjd - b.mid_exposure_mjd) * 1440.0
                        if 3.0 <= gap2 <= 90.0 and b.filtercode == c.filtercode:
                            trip.append((gap, gap2, a, b, c))
        if trip:
            triplets.append({"night": night, "n_triplets": len(trip),
                             "best_gaps_min": [round(trip[0][0], 1), round(trip[0][1], 1)],
                             "obsids": [x.obsid for x in trip[0][2:]]})
        elif pair:
            pairs.append({"night": night, "n_pairs": len(pair),
                          "best_gap_min": round(pair[0][0], 1)})
    return {"n_nights_total": len(by_night),
            "n_nights_with_triplets": len(triplets),
            "n_nights_with_pairs_only": len(pairs),
            "triplet_nights": triplets[:20]}


def verify_provenance(raw_dir: Path) -> dict[str, Any]:
    """Verify SHA-256 of every manifest entry and count orphan files."""
    mp = raw_dir / "manifest.json"
    if not mp.exists():
        return {"manifest_exists": False, "verified": 0, "mismatches": [], "orphan_files": 0}
    m = json.loads(mp.read_text(encoding="utf-8"))
    ok, bad, seen = 0, [], set()
    for rec in m.get("records", []):
        rel = rec.get("local_path") or ""
        p = Path(rel)
        if not p.is_absolute():
            p = raw_dir / p.name
        seen.add(p.name)
        if not p.exists():
            bad.append({"file": p.name, "error": "missing"})
            continue
        digest = sha256_file(p)
        if rec.get("sha256") and digest != rec["sha256"]:
            bad.append({"file": p.name, "error": "sha256 mismatch"})
        else:
            ok += 1
    orphans = [p.name for p in raw_dir.iterdir()
               if p.is_file() and p.suffix in (".fits", ".fz") and p.name not in seen]
    return {"manifest_exists": True, "verified": ok, "mismatches": bad,
            "orphan_files": len(orphans), "orphan_names": orphans[:10]}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fields", default="9-15")
    ap.add_argument("--catalogue", default=str(CATALOGUE))
    ap.add_argument("--max-exposures", type=int, default=15)
    ap.add_argument("--cutout-size", type=float, default=900.0)
    ap.add_argument("--download-workers", type=int, default=1)
    ap.add_argument("--coverage-report", default=str(RESULTS / "search_coverage_complete.json"))
    ap.add_argument("--cadence-report", default=str(RESULTS / "high_cadence_clusters.json"))
    args = ap.parse_args()

    fields = json.loads(Path(args.catalogue).read_text(encoding="utf-8"))["fields"]
    by_rank = {int(f["rank"]): f for f in fields}
    wanted = sorted(parse_range(args.fields))
    cadence: dict[str, Any] = {}
    recovery: dict[str, Any] = {}

    for fid in wanted:
        field = by_rank[fid]
        ra, dec = float(field["cutout_ra_deg"]), float(field["cutout_dec_deg"])
        raw_dir = RAW / f"field_{fid:02d}"
        raw_dir.mkdir(parents=True, exist_ok=True)
        ing = ZTFIngestor(raw_dir, timeout=(20.0, 180.0), max_retries=6,
                          min_request_interval_s=0.6)
        cache_path = raw_dir / "metadata_cache.json"
        if cache_path.exists():
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
            recs = [ObservationRecord.from_metadata_row(r, r.get("source_url", ""))
                    for r in cached]
            LOGGER.info("Field %02d: loaded %d cached metadata rows", fid, len(recs))
        else:
            recs = ing.query_metadata(ra, dec, 2458200.0, 2458800.0)
            cache_path.write_text(
                json.dumps([r.to_dict() for r in recs], indent=2), encoding="utf-8"
            )
        sub = field["dominant_subfield"]
        f_str, ccd_str, qid_str = sub.split("/")
        key = (int(f_str), int(ccd_str[1:]), int(qid_str[1:]))
        subr = [r for r in recs if (r.field, r.ccdid, r.qid) == key]
        if fid in (5, 9, 13):
            cadence[f"field_{fid:02d}"] = cadence_cluster_report(subr)
            cadence[f"field_{fid:02d}"]["selected_high_cadence"] = [
                r.obsid for r in select_high_cadence_exposures(subr, max_exposures=args.max_exposures)
            ]
        import time
        recovery[f"field_{fid:02d}"] = {"attempted": 0, "recovered": [], "still_failed": []}
        for attempt in range(3):
            try:
                recovery[f"field_{fid:02d}"] = recover_partial_downloads(
                    raw_dir, ing, (ra, dec), args.cutout_size
                )
                break
            except Exception as exc:  # noqa: BLE001 - transient archive outage
                LOGGER.warning("Field %02d recovery attempt %d failed: %s", fid, attempt + 1, exc)
                time.sleep(20 * (attempt + 1))
        summary = None
        for attempt in range(3):
            try:
                summary = ingest_and_extract_field(
                    field, max_exposures=args.max_exposures,
                    download_workers=args.download_workers,
                    cutout_size_arcsec=args.cutout_size,
                    include_existing_raw=True,
                    records=recs,
                )
                break
            except Exception as exc:  # noqa: BLE001 - transient archive outage
                LOGGER.warning("Field %02d ingestion attempt %d failed: %s", fid, attempt + 1, exc)
                time.sleep(30 * (attempt + 1))
        if summary is None:
            LOGGER.error("Field %02d could not be ingested", fid)
            continue
        summary["provenance"] = verify_provenance(raw_dir)
        summary["recovery"] = recovery[f"field_{fid:02d}"]
        (PROC / f"field_{fid:02d}" / "ingestion_summary.json").write_text(
            json.dumps(summary, indent=2), encoding="utf-8"
        )
        LOGGER.info("Field %02d done: %s", fid, json.dumps(
            {k: v for k, v in summary.items() if k != "provenance"}))

    # Complete coverage report across all 15 fields, preserving earlier summaries.
    coverage = []
    for fid in range(1, 16):
        sp = PROC / f"field_{fid:02d}" / "ingestion_summary.json"
        if sp.exists():
            s = json.loads(sp.read_text(encoding="utf-8"))
        else:
            s = {"field_rank": fid, "status": "not_ingested"}
        s["provenance"] = verify_provenance(RAW / f"field_{fid:02d}")
        coverage.append(s)
    out = {
        "campaign": "NYENYEZI-002/003",
        "n_fields": len(coverage),
        "n_complete": sum(1 for c in coverage if c.get("status") == "ok"),
        "n_exposures_total": sum(int(c.get("n_exposures", 0)) for c in coverage),
        "n_sci_detections_total": sum(int(c.get("n_sci_detections", 0)) for c in coverage),
        "n_diff_detections_total": sum(int(c.get("n_diff_detections", 0)) for c in coverage),
        "n_download_errors_unresolved": sum(len(c.get("download_errors", [])) for c in coverage),
        "fields": coverage,
    }
    Path(args.coverage_report).write_text(json.dumps(out, indent=2), encoding="utf-8")
    Path(args.cadence_report).write_text(json.dumps(cadence, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in out.items() if k != "fields"}, indent=2))
    print("wrote", args.coverage_report, args.cadence_report, flush=True)


if __name__ == "__main__":
    main()
