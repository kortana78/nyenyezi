"""NYENYEZI-003 offline completion: process on-disk field 09 data, build the
full search-coverage report and high-cadence cluster report from cached
metadata only (zero network access).

Usage:
    python scripts_nyenyezi003_offline_coverage.py
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

import numpy as np

from astra.core.provenance import ObservationRecord, sha256_file
from astra.ingestion.ztf_field import ingest_and_extract_field
from astra.selection.field_selection import select_high_cadence_exposures

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
LOGGER = logging.getLogger(__name__)
RAW = Path("data/raw/nyenyezi002")
PROC = Path("data/processed/nyenyezi002")
RESULTS = Path("results/NYENYEZI-002")
GRID_CACHE = RESULTS / "field_selection_grid_cache.json"


def load_records_for_field(fid: int, field: dict[str, Any]) -> list[ObservationRecord]:
    """Load exposure metadata strictly from local caches (offline)."""
    raw_dir = RAW / f"field_{fid:02d}"
    cache = raw_dir / "metadata_cache.json"
    if cache.exists():
        rows = json.loads(cache.read_text(encoding="utf-8"))
        return [ObservationRecord.from_metadata_row(r, r.get("source_url", ""))
                for r in rows]
    # Fall back to the Phase-1 ecliptic grid cache (covers all 15 fields).
    grid = json.loads(GRID_CACHE.read_text(encoding="utf-8"))
    ra, dec = float(field["cutout_ra_deg"]), float(field["cutout_dec_deg"])
    best = min(grid, key=lambda g: (g["ra"] - ra) ** 2 + (g["dec"] - dec) ** 2)
    rows = best["records"]
    return [ObservationRecord.from_metadata_row(r, "") for r in rows]


def cadence_report(records: list[ObservationRecord], fid: int) -> dict[str, Any]:
    sub = None
    by_night: dict[int, list[ObservationRecord]] = {}
    for r in records:
        by_night.setdefault(int(np.floor(r.mid_exposure_mjd - 0.5)), []).append(r)
    nights = []
    for night, recs in sorted(by_night.items()):
        recs = sorted(recs, key=lambda r: r.mid_exposure_mjd)
        triplets = []
        for i, a in enumerate(recs):
            for j in range(i + 1, len(recs)):
                b = recs[j]
                g1 = (b.mid_exposure_mjd - a.mid_exposure_mjd) * 1440.0
                if not (3.0 <= g1 <= 90.0 and a.filtercode == b.filtercode):
                    continue
                for c in recs[j + 1:]:
                    g2 = (c.mid_exposure_mjd - b.mid_exposure_mjd) * 1440.0
                    if 3.0 <= g2 <= 90.0 and b.filtercode == c.filtercode:
                        triplets.append((g1, g2, [a.obsid, b.obsid, c.obsid]))
        if triplets:
            triplets.sort(key=lambda t: -abs(t[0] - t[1]))
            nights.append({
                "night": night, "n_subfield_exposures": len(recs),
                "n_triplets": len(triplets),
                "best_balanced_gaps_min": [round(triplets[0][0], 1), round(triplets[0][1], 1)],
                "obsids": triplets[0][2],
            })
    chosen = select_high_cadence_exposures(records, max_exposures=15)
    return {
        "field_rank": fid,
        "n_metadata_exposures": len(records),
        "n_nights": len(by_night),
        "n_nights_with_3exp_triplets": len(nights),
        "triplet_nights": nights,
        "n_high_cadence_selected": len(chosen),
        "high_cadence_nights": sorted({int(np.floor(r.mid_exposure_mjd - 0.5)) for r in chosen}),
        "high_cadence_obsids": [r.obsid for r in chosen],
        "metadata_source": "local metadata_cache.json" if (RAW / f"field_{fid:02d}" / "metadata_cache.json").exists()
        else "Phase-1 field_selection_grid_cache.json",
    }


def verify_provenance(raw_dir: Path) -> dict[str, Any]:
    mp = raw_dir / "manifest.json"
    if not mp.exists():
        return {"manifest_exists": False, "verified": 0, "mismatches": [], "orphan_files": 0}
    m = json.loads(mp.read_text(encoding="utf-8"))
    ok, bad, seen = 0, [], set()
    for rec in m.get("records", []):
        p = raw_dir / Path(rec.get("local_path") or "").name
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
               if p.is_file() and (p.suffix == ".fits" or p.name.endswith(".fits.fz"))
               and p.name not in seen]
    return {"manifest_exists": True, "verified": ok, "mismatches": bad,
            "orphan_files": len(orphans)}


def main() -> None:
    cat = json.loads((RESULTS / "search_field_catalogue.json").read_text(encoding="utf-8"))
    by_rank = {int(f["rank"]): f for f in cat["fields"]}

    # Offline field 09 processing from complete on-disk FITS only.
    fid = 9
    field = by_rank[fid]
    recs = load_records_for_field(fid, field)
    sub = field["dominant_subfield"]
    fs, cc, qs = sub.split("/")
    key = (int(fs), int(cc[1:]), int(qs[1:]))
    subr = [r for r in recs if (r.field, r.ccdid, r.qid) == key]
    on_disk = {p.name[:-len("_sciimg.fits")] for p in (RAW / "field_09").glob("*_sciimg.fits")}
    offline_recs = [r for r in subr if r.obsid in on_disk]
    LOGGER.info("Field 09 offline: %d subfield metadata exposures, %d complete on disk",
                len(subr), len(offline_recs))
    summary9 = ingest_and_extract_field(
        field, max_exposures=15, records=offline_recs, offline=True,
        include_existing_raw=True,
    )
    summary9["provenance"] = verify_provenance(RAW / "field_09")
    summary9["status"] = "partial_recovered_offline"
    (PROC / "field_09" / "ingestion_summary.json").write_text(
        json.dumps(summary9, indent=2), encoding="utf-8"
    )

    # High-cadence cluster investigation for fields 05, 09, 13 (no downloads).
    cadence = {}
    for fid in (5, 9, 13):
        recs_all = load_records_for_field(fid, by_rank[fid])
        f_str, ccd_str, qid_str = by_rank[fid]["dominant_subfield"].split("/")
        k = (int(f_str), int(ccd_str[1:]), int(qid_str[1:]))
        subr = [r for r in recs_all if (r.field, r.ccdid, r.qid) == k]
        cadence[f"field_{fid:02d}"] = cadence_report(subr, fid)
    (RESULTS / "high_cadence_clusters.json").write_text(
        json.dumps(cadence, indent=2), encoding="utf-8"
    )

    # Complete search-coverage report across all 15 fields.
    coverage = []
    for fid in range(1, 16):
        sp = PROC / f"field_{fid:02d}" / "ingestion_summary.json"
        s = json.loads(sp.read_text(encoding="utf-8")) if sp.exists() else {
            "field_rank": fid, "status": "not_ingested_bandwidth_cap",
            "n_exposures": 0, "n_sci_detections": 0, "n_diff_detections": 0,
            "download_errors": [],
        }
        s["provenance"] = verify_provenance(RAW / f"field_{fid:02d}")
        coverage.append(s)
    out = {
        "campaign": "NYENYEZI-002 / NYENYEZI-003 Priority 1",
        "date": "2026-12-27",
        "bandwidth_cap_mb": 200,
        "n_fields": len(coverage),
        "n_fully_ingested": sum(1 for c in coverage if c.get("status") == "ok"),
        "n_partially_ingested": sum(1 for c in coverage if "partial" in str(c.get("status", ""))),
        "n_not_ingested": sum(1 for c in coverage if str(c.get("status", "")).startswith("not_ingested")),
        "n_exposures_total": sum(int(c.get("n_exposures", 0)) for c in coverage),
        "n_sci_detections_total": sum(int(c.get("n_sci_detections", 0)) for c in coverage),
        "n_diff_detections_total": sum(int(c.get("n_diff_detections", 0)) for c in coverage),
        "n_manifest_files_verified": sum(int(c["provenance"].get("verified", 0)) for c in coverage),
        "n_manifest_mismatches": sum(len(c["provenance"].get("mismatches", [])) for c in coverage),
        "fields": coverage,
    }
    (RESULTS / "search_coverage_complete.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8"
    )
    print(json.dumps({k: v for k, v in out.items() if k != "fields"}, indent=2))
    for fid, c in enumerate(coverage, 1):
        print(f"  field {fid:02d}: {c['status']:<28} exps={c.get('n_exposures', 0):>2} "
              f"sci={c.get('n_sci_detections', 0):>6} diff={c.get('n_diff_detections', 0):>5} "
              f"prov_ok={c['provenance'].get('verified', 0)}")


if __name__ == "__main__":
    main()
