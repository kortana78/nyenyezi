"""NYENYEZI-002 Phase 3: controlled association ablation vs ASTRA-001 baseline.

Runs identical ASTRA-001 detections through the original linear tracklet finder
and through NYENYEZI-002's improved association with individual switches disabled,
measuring purity against authoritative JPL Horizons detection-level ground truth
and recall of genuine Horizons-confirmed detection pairs.

Usage:
    python scripts_nyenyezi002_ablate_association.py
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from astra.core.config import get_section, load_config
from astra.tracking.association_v2 import AssociationConfig, associate_tracklets_v2
from astra.tracking.tracklet import find_tracklets

PROC = Path("data/processed/astra001")
OUT = Path("results/NYENYEZI-002/association_ablation.json")


def evaluate(name: str, tracklets: list, ground_pairs: set[tuple[int, int]],
             ground_detections: dict[int, str], elapsed: float,
             min_tracklet_points: int = 3) -> dict:
    n = len(tracklets)
    true_tr = 0
    recovered_pairs: set[tuple[int, int]] = set()
    for trk in tracklets:
        idxs = sorted(trk["detection_indices"] if isinstance(trk, dict) else trk.detection_indices)
        desigs = [ground_detections[k] for k in idxs if k in ground_detections]
        # A valid known-object tracklet must contain >=2 detections of one known
        # object and no detections from other objects (no contamination).
        if desigs:
            counts = pd.Series(desigs).value_counts()
            if counts.iloc[0] >= 2 and len(counts) == 1:
                true_tr += 1
        for a_i in range(len(idxs)):
            for b_i in range(a_i + 1, len(idxs)):
                pair = (idxs[a_i], idxs[b_i])
                if pair in ground_pairs:
                    recovered_pairs.add(pair)
    return {
        "name": name,
        "n_tracklets": n,
        "n_known_object_tracklets": true_tr,
        "purity": true_tr / n if n else 0.0,
        "n_ground_truth_pairs": len(ground_pairs),
        "n_recovered_ground_truth_pairs": len(recovered_pairs),
        "pair_recall": len(recovered_pairs) / len(ground_pairs) if ground_pairs else 0.0,
        "elapsed_s": round(elapsed, 2),
    }


def main() -> None:
    cfg = load_config("configs/astra001.yaml")
    trk_cfg = get_section(cfg, "tracking")
    det = pd.read_csv(PROC / "detections.csv")
    rec = pd.read_csv(PROC / "horizons_recovery.csv")
    detections = det.to_dict("records")
    matched = rec[rec["matched"]].copy()
    ground_detections: dict[int, str] = {
        int(row["det_idx"]): str(row["designation"])
        for _, row in matched.iterrows()
    }
    ground_pairs: set[tuple[int, int]] = set()
    for desig, g in matched.groupby("designation"):
        idxs = sorted(int(k) for k in g["det_idx"])
        for a in range(len(idxs)):
            for b in range(a + 1, len(idxs)):
                ground_pairs.add((idxs[a], idxs[b]))
    print(f"Ground truth: {len(ground_detections)} Horizons-matched detections, "
          f"{len(ground_pairs)} same-object detection pairs", flush=True)

    results = []
    t0 = time.time()
    base = find_tracklets(
        detections,
        ransac_iterations=trk_cfg["ransac_iterations"],
        tolerance_arcsec=trk_cfg["ransac_tolerance_arcsec"],
        min_observations=trk_cfg["min_observations_per_tracklet"],
        max_residual_rms_arcsec=trk_cfg["max_residual_rms_arcsec"],
        chi2_dof_max=trk_cfg["chi2_dof_max"],
        min_speed_deg_per_day=trk_cfg["min_angular_speed_deg_per_day"],
        max_speed_deg_per_day=trk_cfg["max_angular_speed_deg_per_day"],
        association_sigma=trk_cfg["association_sigma"],
        min_time_baseline_hours=trk_cfg["min_time_baseline_hours"],
        max_time_baseline_days=trk_cfg["max_time_baseline_days"],
        seed=cfg["experiment"]["seed"],
    )
    results.append(evaluate("ASTRA-001 baseline (3-point linear)", base,
                            ground_pairs, ground_detections, time.time() - t0))
    print(results[-1], flush=True)

    variants = [
        ("V2 full", AssociationConfig()),
        ("ablate: no pair-motion gate", AssociationConfig(enable_pair_motion_gate=False)),
        ("ablate: no time-dependent radius", AssociationConfig(enable_time_dependent_radius=False)),
        ("ablate: no quadratic fit", AssociationConfig(enable_quadratic=False)),
        ("ablate: no photometric QC", AssociationConfig(enable_photometric_qc=False)),
        ("ablate: no conflict resolution", AssociationConfig(enable_conflict_resolution=False)),
        ("ablate: single neighbour", AssociationConfig(enable_multi_neighbour=False)),
        ("V2 with min_detections=4", AssociationConfig(min_detections=4, min_exposures=4)),
    ]
    for name, acfg in variants:
        t0 = time.time()
        trks = associate_tracklets_v2(detections, cfg=acfg)
        trks_dict = [t.to_dict() for t in trks]
        results.append(evaluate(name, trks_dict, ground_pairs, ground_detections, time.time() - t0))
        print(results[-1], flush=True)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8") as fh:
        json.dump({
            "dataset": str(PROC / "detections.csv"),
            "n_detections": len(detections),
            "n_exposures": int(det["obsid"].nunique()),
            "ground_truth": {
                "matched_detections": ground_detections,
                "n_same_object_pairs": len(ground_pairs),
                "designations": sorted(set(ground_detections.values())),
            },
            "config_full_v2": AssociationConfig().to_dict(),
            "results": results,
        }, fh, indent=2)
    print(f"Wrote {OUT}", flush=True)


if __name__ == "__main__":
    main()
