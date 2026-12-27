"""NYENYEZI-003: multi-seed synthetic injection benchmark of the orbit-first
engine in real ZTF field-05 exposure geometry (in-field confusion included).

Usage:
    python scripts_nyenyezi003_validate_injection.py
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from astra.orbit.kepler import predict_topocentric, utc_jd_to_tdb
from astra.orbit.orbit_first_engine import associate_seed_orbit_first
from scripts_nyenyezi003_orbit_first import exposure_index, field_detections

OUT = Path("results/NYENYEZI-003/validation_injection_multiseed.json")


def main() -> None:
    t0 = time.time()
    dets, _, _ = field_detections(5)
    ei = exposure_index(dets)
    exps = sorted((o for o in ei if o != "__cosd__"), key=lambda o: ei[o]["jd"])
    epoch = float(utc_jd_to_tdb(ei[exps[0]]["jd"]))
    jd = np.array([ei[o]["jd"] for o in exps])
    # Synthetic MBA transiting the centre of field 05 on 3 consecutive nights.
    a, e, inc, om, w, ma0 = 2.6, 0.12, 8.0, 219.0, 25.0, 45.75
    pra, pdec, _ = predict_topocentric(a, e, inc, om, w, ma0, epoch, jd)
    nights = sorted({ei[o]["night"] for o in exps})
    multi = [n for n in nights if sum(1 for o in exps if ei[o]["night"] == n) >= 2][:3]
    clean = [d for d in dets if d["origin"] != "diff" or d["has_sci_counterpart"]]

    rows = []
    for s in range(6):
        rng = np.random.default_rng(20261227 + s)
        inj = []
        for night in multi:
            for o in [x for x in exps if ei[x]["night"] == night][:2]:
                i = exps.index(o)
                inj.append({
                    "obsid": o, "mid_exposure_mjd": ei[o]["mjd"],
                    "ra": float(pra[i] + rng.normal(0, 0.35 / 3600) /
                                max(np.cos(np.radians(pdec[i])), 0.1)),
                    "dec": float(pdec[i] + rng.normal(0, 0.35 / 3600)),
                    "astrometric_sigma_arcsec": 0.35, "snr": 8.0, "fwhm_pix": 3.0,
                    "mag": 20.5, "origin": "diff", "has_sci_counterpart": True,
                    "qc_flags": (), "field_rank": 5,
                })
        all_d = clean + inj
        i0 = len(clean)
        ei2 = exposure_index(all_d)
        exps2 = sorted((o for o in ei2 if o != "__cosd__"), key=lambda o: ei2[o]["jd"])
        trees = {o: ei2[o]["tree"] for o in exps2}
        cands, st = associate_seed_orbit_first(
            {"indices": (i0, i0 + 1), "rank": 1}, all_d, ei2, exps2, trees, max_iod=40
        )
        best = max((sum(k >= i0 for k in c.detection_indices) for c in cands), default=0)
        best_rms = min((c.rms_arcsec for c in cands), default=None)
        rows.append({
            "seed": s, "n_injected": len(inj), "n_recovered": best,
            "n_candidates": len(cands), "best_rms_arcsec": best_rms,
            "n_iod_attempts": st["n_iod"], "n_hyps": st["n_hyps"],
        })
        print(json.dumps(rows[-1]), flush=True)

    summary = {
        "field": 5, "true_orbit": {"a_au": a, "e": e, "i_deg": inc,
                                   "om_deg": om, "w_deg": w, "ma_deg": ma0},
        "n_seeds": len(rows),
        "n_full_recoveries": sum(1 for r in rows if r["n_recovered"] == r["n_injected"]),
        "elapsed_s": round(time.time() - t0, 1),
        "runs": rows,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "runs"}, indent=2))


if __name__ == "__main__":
    main()
