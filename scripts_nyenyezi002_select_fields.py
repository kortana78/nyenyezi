"""NYENYEZI-002 Phase 1: rank and select initial ZTF discovery fields.

Queries real IRSA ZTF science metadata over an ecliptic grid, computes quality,
cadence, depth, crowding and independent-survey metrics, and writes a ranked
catalogue of 10-20 fields with explicit selection reasons.

Usage:
    python scripts_nyenyezi002_select_fields.py --max-select 15
"""

from __future__ import annotations

import argparse
import json
import logging
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from astra.selection.field_selection import (
    MetadataQuerier,
    gaia_star_density,
    generate_ecliptic_grid,
    greedy_select,
    mast_ps1_image_count,
    save_catalogue,
    score_candidate_field,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jd-min", type=float, default=2458200.0)
    ap.add_argument("--jd-max", type=float, default=2458800.0)
    ap.add_argument("--lon-step", type=float, default=20.0)
    ap.add_argument("--latitudes", type=float, nargs="+", default=[-12.0, 0.0, 12.0])
    ap.add_argument("--max-select", type=int, default=15)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--out", default="results/NYENYEZI-002/search_field_catalogue.json")
    args = ap.parse_args()

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path = out_path.parent / "field_selection_grid_cache.json"

    querier = MetadataQuerier()
    grid = generate_ecliptic_grid(args.lon_step, tuple(args.latitudes))
    logging.info("Generated %d ecliptic grid positions", len(grid))

    def fetch(pos):
        ra, dec, lon, lat = pos
        for attempt in range(3):
            try:
                recs = querier.query(ra, dec, args.jd_min, args.jd_max)
                return {"ra": ra, "dec": dec, "lon": lon, "lat": lat,
                        "records": [r.to_dict() for r in recs]}
            except Exception as exc:
                logging.warning("Grid (%.1f, %.1f) attempt %d failed: %s", lon, lat, attempt + 1, exc)
                time.sleep(2 ** attempt)
        return {"ra": ra, "dec": dec, "lon": lon, "lat": lat, "records": []}

    if cache_path.exists():
        with cache_path.open("r", encoding="utf-8") as fh:
            grid_data = json.load(fh)
        logging.info("Loaded %d cached grid positions from %s", len(grid_data), cache_path)
    else:
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            grid_data = list(ex.map(fetch, grid))
        with cache_path.open("w", encoding="utf-8") as fh:
            json.dump(grid_data, fh)
        logging.info("Cached grid metadata to %s", cache_path)

    scored = []
    for entry in grid_data:
        from astra.core.provenance import ObservationRecord
        recs = [ObservationRecord(**{k: v for k, v in r.items()
                                     if k in ObservationRecord.__dataclass_fields__})
                for r in entry["records"]]
        fs = score_candidate_field(entry["ra"], entry["dec"], entry["lon"], entry["lat"], recs)
        scored.append(fs)
    logging.info("Scored %d grid positions; top total_score=%.3f",
                 len(scored), max(f.total_score for f in scored))

    top_pool = sorted(scored, key=lambda f: -f.total_score)[:args.max_select * 3 + 10]
    with ThreadPoolExecutor(max_workers=4) as ex:
        gaia_futs = [ex.submit(gaia_star_density, f.cutout_ra_deg, f.cutout_dec_deg)
                     if np.isfinite(f.cutout_ra_deg) else None for f in top_pool]
        ps1_futs = [ex.submit(mast_ps1_image_count, f.cutout_ra_deg, f.cutout_dec_deg)
                    if np.isfinite(f.cutout_ra_deg) else None for f in top_pool]
        # Re-score with real crowding + PS1 coverage.
        cache_lookup = {(round(e["lon"], 6), round(e["lat"], 6)): e["records"] for e in grid_data}
        for i, f in enumerate(top_pool):
            gaia = gaia_futs[i].result() if gaia_futs[i] else -1
            ps1 = ps1_futs[i].result() if ps1_futs[i] else -1
            recs = [ObservationRecord(**{k: v for k, v in r.items()
                                         if k in ObservationRecord.__dataclass_fields__})
                    for r in cache_lookup[(round(f.ecliptic_lon_deg, 6), round(f.ecliptic_lat_deg, 6))]]
            rescored = score_candidate_field(
                f.ra_deg, f.dec_deg, f.ecliptic_lon_deg, f.ecliptic_lat_deg,
                recs, gaia_count=gaia, ps1_count=ps1,
            )
            scored[scored.index(f)] = rescored
        # Fresh pool after rescoring
        top_pool = sorted(scored, key=lambda x: -x.total_score)[:args.max_select * 3 + 10]

    chosen = greedy_select(scored, n_select=args.max_select)
    save_catalogue(chosen, out_path)
    pd.DataFrame([f.to_dict() for f in chosen]).to_csv(
        out_path.with_suffix(".csv"), index=False
    )
    print(f"Selected {len(chosen)} fields -> {out_path}", flush=True)
    for f in chosen:
        print(
            f"#{f.rank:02d} RA={f.ra_deg:.3f} Dec={f.dec_deg:+.3f} "
            f"ecl=({f.ecliptic_lon_deg:.0f},{f.ecliptic_lat_deg:+.0f}) "
            f"sub={f.dominant_subfield} n={f.n_exposures_subfield} "
            f"nights={f.n_nights}({f.n_nights_multi_exp} multi) "
            f"base={f.baseline_days:.0f}d seeing={f.median_seeing_arcsec:.2f}\" "
            f"maglim={f.median_maglimit:.2f} gaia={f.gaia_g20_025deg:.0f} "
            f"ps1={f.ps1_coverage_images} score={f.total_score:.3f}",
            flush=True,
        )


if __name__ == "__main__":
    main()
