"""NYENYEZI-003 Priority 4/5: known-object elimination for ITF-only
multi-night orbit links using local JPL SBDB H<=20 elements, authoritative
JPL Horizons, and MPC Check Near-Duplicates.

Only small text API queries are made (a few kB per shortlisted designation).
Usage:
    python scripts_nyenyezi003_eliminate_itf_candidates.py
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from astra.ingestion.mpc_itf import parse_obs80_line
from astra.orbit.kepler import predict_topocentric
from astra.tracking.astrometry import angular_separation_arcsec
from astra.validation.crossmatch import horizons_ephemerides, load_sbdb_elements
from astra.validation.mpc_cnd import query_cnd

OUT = Path("results/NYENYEZI-003")
SBDB = Path("data/raw/sbdb_mba_H20.json")


def eliminate(c: dict[str, Any], elements) -> dict[str, Any]:
    lines = c.get("obs80", [])
    recs = [r for line in lines if (r := parse_obs80_line(line)) is not None]
    if not recs:
        return {"status": "no_obs80", "horizons": {}, "cnd": {}}
    jds = np.array([r["jd"] for r in recs])
    ra = np.array([r["ra_deg"] for r in recs])
    dec = np.array([r["dec_deg"] for r in recs])
    # Local two-body prefilter over all H<=20 asteroids (5 deg cone).
    ra_c, dec_c = float(np.median(ra)), float(np.median(dec))
    a = elements["a"].to_numpy(float); e = elements["e"].to_numpy(float)
    i = elements["i"].to_numpy(float); om = elements["om"].to_numpy(float)
    w = elements["w"].to_numpy(float); ma = elements["ma"].to_numpy(float)
    epoch = elements["epoch"].to_numpy(float)
    pdes = elements["pdes"].astype(str).to_numpy()
    valid = np.isfinite(a) & (a > 0) & (e >= 0) & (e < 0.99) & np.isfinite(epoch)
    idx = np.flatnonzero(valid)
    min_sep = np.full(len(idx), np.inf)
    for jd in jds[::max(1, len(jds) // 3)]:
        pra, pdec, _ = predict_topocentric(a[idx], e[idx], i[idx], om[idx], w[idx],
                                           ma[idx], epoch[idx], jd)
        sep = np.asarray(angular_separation_arcsec(
            np.full(len(idx), ra_c), np.full(len(idx), dec_c), pra, pdec)) / 3600.0
        min_sep = np.minimum(min_sep, sep)
    short = idx[min_sep <= 5.0]
    # Rank by proximity to the observations at exact epochs.
    scores = []
    for k in short[:5000]:
        pra, pdec, _ = predict_topocentric(a[k], e[k], i[k], om[k], w[k], ma[k],
                                           epoch[k], jds)
        sep = np.asarray(angular_separation_arcsec(ra, dec, pra, pdec))
        scores.append((float(np.mean(sep)), pdes[k]))
    scores.sort()
    best_known = None
    n_queried = 0
    for mean_sep, desig in scores[:12]:
        n_queried += 1
        try:
            eph = horizons_ephemerides(desig, jds, observatory="675")
            if eph is None:
                continue
            hsep = np.asarray(angular_separation_arcsec(ra, dec, eph["ra"], eph["dec"]))
            if float(np.mean(hsep)) <= 10.0:
                best_known = {"designation": desig, "mean_sep_arcsec": float(np.mean(hsep)),
                              "max_sep_arcsec": float(np.max(hsep))}
                break
        except Exception:  # noqa: BLE001
            continue
    cnd = {"n_matches": 0, "matches": []}
    try:
        raw_cnd = query_cnd(lines)
        matches = [m for m in (raw_cnd or []) if m]
        cnd["n_matches"] = len(matches)
        cnd["matches"] = matches[:10]
    except Exception as exc:  # noqa: BLE001
        cnd["error"] = str(exc)
    # CND against the MPC archive always returns each ITF observation itself.
    # Only matches to *different* records (official numbered/provisional
    # designations) or an authoritative Horizons match identify a known object.
    input_lines = {str(line).strip() for line in lines}
    official_cnd = [m for m in cnd["matches"]
                    if str(m).strip() not in input_lines]
    cnd["n_official_designation_matches"] = len(official_cnd)
    cnd["official_matches"] = official_cnd[:10]
    return {
        "horizons": {"n_queried": n_queried, "accepted": best_known is not None,
                     "best": best_known},
        "cnd": cnd,
        "status": "known_object" if (best_known or official_cnd)
                  else "unmatched_itf_link_needs_authoritative_mpc_check",
    }


def main() -> None:
    path = OUT / "itf_only_candidates.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    cands = data.get("candidates", [])
    if not cands:
        print("0 ITF-only multi-night links — no elimination needed.")
        return
    elements = load_sbdb_elements(SBDB)
    out = []
    for c in cands[:30]:
        res = eliminate(c, elements)
        c.update(res)
        out.append(c)
    (OUT / "itf_only_eliminated.json").write_text(json.dumps(out, indent=2, default=str),
                                                 encoding="utf-8")
    print("known:", sum(1 for c in out if c["status"] == "known_object"),
          "unmatched:", sum(1 for c in out if c["status"] == "unmatched_itf_link"))


if __name__ == "__main__":
    main()
