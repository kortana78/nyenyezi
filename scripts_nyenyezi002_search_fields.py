"""NYENYEZI-002 Phase 2: search selected ZTF fields with individual exposures.

Usage:
    python scripts_nyenyezi002_search_fields.py --fields 1-5 --max-exposures 12
"""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

from astra.ingestion.ztf_field import ingest_and_extract_field

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")


def parse_field_range(spec: str) -> set[int]:
    out: set[int] = set()
    for part in spec.split(","):
        part = part.strip()
        if "-" in part:
            a, b = part.split("-")
            out.update(range(int(a), int(b) + 1))
        elif part:
            out.add(int(part))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalogue", default="results/NYENYEZI-002/search_field_catalogue.json")
    ap.add_argument("--fields", default="1-5")
    ap.add_argument("--cutout-size", type=float, default=900.0)
    ap.add_argument("--max-exposures", type=int, default=12)
    ap.add_argument("--download-workers", type=int, default=1)
    ap.add_argument("--coverage-report", default="results/NYENYEZI-002/search_coverage.json")
    args = ap.parse_args()

    with Path(args.catalogue).open("r", encoding="utf-8") as fh:
        fields = json.load(fh)["fields"]
    wanted = parse_field_range(args.fields)
    summaries = []
    for field in fields:
        if int(field["rank"]) not in wanted:
            continue
        summaries.append(ingest_and_extract_field(
            field, cutout_size_arcsec=args.cutout_size,
            max_exposures=args.max_exposures,
            download_workers=args.download_workers,
        ))
    report_path = Path(args.coverage_report)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    with report_path.open("w", encoding="utf-8") as fh:
        json.dump({"phase": 2, "fields": summaries}, fh, indent=2)
    print(json.dumps(summaries, indent=2), flush=True)


if __name__ == "__main__":
    main()
