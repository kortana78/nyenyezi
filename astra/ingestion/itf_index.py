"""Streaming index of the MPC Isolated Tracklet File (ITF) for NYENYEZI-003.

The full ITF has ~8.9 million 80-column observation records. This module reads
it once in a streaming pass (no large in-memory table) and extracts:

* global statistics (record count, observatory distribution, unique ITF
  designations, observation-type distribution, date span);
* every observation within a configurable sky/time window around our ZTF
  search fields (for cross-reference with our own detections);
* every Palomar/ZTF (I41) ITF observation (a real seed source of isolated
  tracklets from the same survey);
* same-night tracklets formed from the extracted observations.

No network access is performed.
"""

from __future__ import annotations

import csv
import gzip
import json
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

from astra.ingestion.mpc_itf import _MONTH_START_JD, parse_obs80_line
from astra.tracking.astrometry import angular_separation_arcsec


def build_itf_index(
    itf_path: str | Path = "data/raw/mpc/itf.txt.gz",
    catalogue_path: str | Path = "results/NYENYEZI-002/search_field_catalogue.json",
    out_dir: str | Path = "data/processed/mpc",
    jd_min: float = 2458150.0,
    jd_max: float = 2458850.0,
    radius_deg: float = 1.0,
) -> dict[str, Any]:
    """One streaming pass over the ITF; write compact cross-reference tables."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    fields = json.loads(Path(catalogue_path).read_text(encoding="utf-8"))["fields"]
    centers = [(int(f["rank"]), float(f["cutout_ra_deg"]), float(f["cutout_dec_deg"]))
               for f in fields]

    stats = {
        "n_lines": 0,
        "n_parsed": 0,
        "n_unparsed": 0,
        "obscode_counts": Counter(),
        "year_counts": Counter(),
        "obs_type_counts": Counter(),
        "designation_counts": Counter(),
        "jd_min": np.inf,
        "jd_max": -np.inf,
        "n_i41": 0,
        "n_near_fields": 0,
    }
    near_rows: list[dict[str, Any]] = []
    i41_rows: list[dict[str, Any]] = []
    columns = ["packed_desig", "discovery_asterisk", "note1", "obs_type",
               "jd", "ra_deg", "dec_deg", "mag", "mag_band", "obscode", "raw"]

    with gzip.open(itf_path, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            stats["n_lines"] += 1
            rec = parse_obs80_line(line)
            if rec is None:
                stats["n_unparsed"] += 1
                continue
            stats["n_parsed"] += 1
            stats["obscode_counts"][rec["obscode"]] += 1
            stats["year_counts"][rec["year"]] += 1
            stats["obs_type_counts"][rec["obs_type"]] += 1
            stats["designation_counts"][rec["packed_desig"]] += 1
            if rec["jd"] < stats["jd_min"]:
                stats["jd_min"] = rec["jd"]
            if rec["jd"] > stats["jd_max"]:
                stats["jd_max"] = rec["jd"]

            is_i41 = rec["obscode"] == "I41"
            in_window = jd_min <= rec["jd"] <= jd_max
            if is_i41:
                stats["n_i41"] += 1
                i41_rows.append({k: rec[k] for k in columns})
            if in_window and abs(rec["dec_deg"]) <= 90.0:
                # Cheap dec strip prefilter before exact angular separation.
                dec = rec["dec_deg"]
                ra = rec["ra_deg"]
                hits = [rank for rank, cra, cdec in centers
                        if abs(dec - cdec) <= radius_deg + 0.01
                        and abs(((ra - cra + 180.0) % 360.0) - 180.0)
                        <= radius_deg / max(np.cos(np.radians(dec)), 0.1) + 0.01]
                if hits:
                    exact = [rank for rank in hits
                             if float(angular_separation_arcsec(
                                 ra, dec,
                                 next(c[1] for c in centers if c[0] == rank),
                                 next(c[2] for c in centers if c[0] == rank)
                             )) <= radius_deg * 3600.0]
                    if exact:
                        row = {k: rec[k] for k in columns}
                        row["field_ranks"] = ";".join(str(r) for r in exact)
                        near_rows.append(row)
                        stats["n_near_fields"] += 1
            if stats["n_parsed"] % 2000000 == 0:
                print(f"  ITF stream: {stats['n_parsed']:,} records", flush=True)

    def write_csv(rows: list[dict[str, Any]], path: Path) -> None:
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else columns)
            w.writeheader()
            w.writerows(rows)

    write_csv(near_rows, out / "itf_near_fields.csv")
    write_csv(i41_rows, out / "itf_i41.csv")

    # Same-night tracklet grouping on the extracted subsets.
    def tracklets(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
        g: dict[tuple[str, str, int], list[dict[str, Any]]] = defaultdict(list)
        for r in rows:
            night = int(np.floor(float(r["jd"]) - 0.5))
            g[(r["packed_desig"], r["obscode"], night)].append(r)
        out_t = []
        for (desig, obscode, night), obs in sorted(g.items()):
            obs.sort(key=lambda r: float(r["jd"]))
            if len(obs) >= 2:
                out_t.append({
                    "packed_desig": desig, "obscode": obscode, "night": night,
                    "n_obs": len(obs),
                    "jd_start": obs[0]["jd"], "jd_end": obs[-1]["jd"],
                    "ra_deg": obs[0]["ra_deg"], "dec_deg": obs[0]["dec_deg"],
                    "ra_end_deg": obs[-1]["ra_deg"], "dec_end_deg": obs[-1]["dec_deg"],
                    "mag": obs[0]["mag"],
                })
        return out_t

    near_t = tracklets(near_rows)
    i41_t = tracklets(i41_rows)
    (out / "itf_near_tracklets.json").write_text(json.dumps(near_t, indent=2), encoding="utf-8")
    (out / "itf_i41_tracklets.json").write_text(json.dumps(i41_t, indent=2), encoding="utf-8")

    summary = {
        "source": str(itf_path),
        "indexed_utc": datetime.now(timezone.utc).isoformat(),
        "n_lines": stats["n_lines"],
        "n_parsed": stats["n_parsed"],
        "n_unparsed": stats["n_unparsed"],
        "n_unique_designations": len(stats["designation_counts"]),
        "n_designations_multi_night": sum(1 for v in stats["designation_counts"].values() if v >= 2),
        "jd_min": stats["jd_min"], "jd_max": stats["jd_max"],
        "top_obscodes": stats["obscode_counts"].most_common(20),
        "obs_type_counts": stats["obs_type_counts"].most_common(12),
        "n_i41_observations": stats["n_i41"],
        "n_i41_tracklets": len(i41_t),
        "n_near_field_observations": stats["n_near_fields"],
        "n_near_field_tracklets": len(near_t),
        "time_window_jd": [jd_min, jd_max], "radius_deg": radius_deg,
    }
    (out / "itf_index_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary
