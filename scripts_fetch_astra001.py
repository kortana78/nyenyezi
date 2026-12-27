"""Fetch ASTRA-001 ZTF public cutouts using configs/astra001.yaml."""

import logging
import sys
from pathlib import Path

from astra.core.config import get_section, load_config
from astra.ingestion.ztf import ZTFIngestor

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")

cfg = load_config()
ing = get_section(cfg, "ingestion")
ingestor = ZTFIngestor(
    raw_dir=ing["raw_dir"],
    timeout=tuple(ing["request_timeout_s"]),
    max_retries=ing["max_retries"],
    backoff_base_s=ing["backoff_base_s"],
    min_request_interval_s=ing["min_request_interval_s"],
)
records, results = ingestor.ingest_field(
    ra_deg=ing["ra_deg"],
    dec_deg=ing["dec_deg"],
    obsjd_min=ing["obsjd_min"],
    obsjd_max=ing["obsjd_max"],
    max_infobits=ing["max_infobits"],
    cutout_size_arcsec=ing["cutout_size_arcsec"],
    products=ing["products"],
)
ok = [r for r in results if not r.error]
print(f"DONE: {len(records)} exposures, {len(ok)} products downloaded", flush=True)
sys.exit(0 if len(ok) >= 20 else 1)
