"""NYENYEZI-002 Phases 5/8/9: candidate dossiers and draft ADES PSV.

Builds complete, provenance-linked Markdown dossiers for every orbit-linked
unmatched candidate and generates a draft ADES 2022 PSV file for human review
(no automatic submission to the MPC).

Usage:
    python scripts_nyenyezi002_build_dossiers.py
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from astra.ranking.candidate_rank import RankingConfig, apply_quality_gates, compute_rank, morphology_check
from astra.reporting.ades import candidate_to_ades_rows, write_ades_psv
from astra.tracking.association_v2 import AssociationConfig, TrajectoryFit, TrackletV2
from astra.validation.cross_survey import check_candidate_cross_survey

PROC = Path("data/processed/nyenyezi002")
RESULTS = Path("results/NYENYEZI-002")


def _load_all_links() -> list[dict]:
    out = []
    for p in sorted(PROC.glob("field_*/pair_orbit_links.json")):
        out.extend(json.loads(p.read_text(encoding="utf-8")).get("links", []))
    return out


def _candidate_rank(cand: dict) -> tuple[bool, list[str], float, dict]:
    """Apply ASTRA-002/NYENYEZI-002 quality gates to a candidate dossier."""
    cfg = RankingConfig()
    mjds = np.asarray(cand["mjds"])
    ra = np.asarray(cand["ra_deg"])
    dec = np.asarray(cand["dec_deg"])
    sigma = np.asarray(cand["sigma_arcsec"])
    from astra.tracking.association_v2 import fit_trajectory
    from astra.tracking.cross_night import CrossNightSolution
    from astra.tracking.astrometry import sky_to_tangent
    ra0, dec0 = float(np.mean(ra)), float(np.mean(dec))
    x, y = sky_to_tangent(ra, dec, ra0, dec0)
    fit = fit_trajectory(mjds, ra, dec, sigma, ra0_deg=ra0, dec0_deg=dec0)
    trk = TrackletV2(
        tracklet_id=cand["candidate_id"],
        detection_indices=cand["detection_indices"],
        obsids=cand["obsids"], mjds=cand["mjds"], ra_deg=cand["ra_deg"],
        dec_deg=cand["dec_deg"], sigma_arcsec=cand["sigma_arcsec"],
        mags=cand["mags"], snrs=cand["snrs"], fit=fit,
        n_nights=int(cand["n_nights"]),
    )
    hor = cand.get("horizons", {})
    cnd = cand.get("mpc_cnd", {})
    fails = apply_quality_gates(
        trk, cfg, cand["n_diff"], cnd.get("n_matches", 0),
        hor["best"]["max_sep_arcsec"] if hor.get("best") else np.inf,
        hor["best"]["reduced_chi2"] if hor.get("best") else np.inf,
    )
    orb = cand.get("orbit_solution", {})
    orbit_ok = bool(orb.get("success") and orb.get("rms_arcsec", 99) <= 1.0
                    and 0.8 <= orb.get("a_au", 0) <= 30.0)
    score, comp = compute_rank(trk, cfg, cand["n_diff"],
                               min(hor["best"]["per_epoch_sep_arcsec"]) if hor.get("best") else np.inf,
                               orbit_ok, True)
    return (len(fails) == 0), fails, score, comp


def write_dossier(cand: dict, cross: dict, gates: tuple[bool, list[str], float, dict],
                  provenance_rows: list[dict], out_dir: Path) -> Path:
    passed, fails, score, comp = gates
    orb = cand.get("orbit_solution", {})
    hor = cand.get("horizons", {})
    cnd = cand.get("mpc_cnd", {})
    lines = [
        f"# Candidate dossier: {cand['candidate_id']}",
        "",
        f"**Quality gates:** {'PASS' if passed else 'FAIL'} "
        + (", ".join(f"`{f}`" for f in fails) if fails else "all gates passed"),
        f"**Transparent rank score:** {score:.3f}",
        f"**Status:** `{cand['status']}` — candidate only, NOT a discovery.",
        "",
        "## Astrometry (individual exposures, mid-exposure UTC MJD)",
        "",
        "| MJD | RA (deg) | Dec (deg) | sigma (arcsec) | mag | SNR | origin | obsid |",
        "| ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |",
    ]
    for k in range(len(cand["mjds"])):
        mag = cand["mags"][k]
        mag_s = f"{mag:.2f}" if mag is not None and np.isfinite(mag) else "—"
        lines.append(
            f"| {cand['mjds'][k]:.6f} | {cand['ra_deg'][k]:.7f} | {cand['dec_deg'][k]:.7f} | "
            f"{cand['sigma_arcsec'][k]:.3f} | {mag_s} | {cand['snrs'][k]:.1f} | "
            f"{cand['origin'][k]} | {cand['obsids'][k]} |"
        )
    lines += [
        "",
        "## Preliminary orbital solution (two-body, Cartesian range-seeded)",
        "",
        f"- a = {orb.get('a_au', np.nan):.3f} au, e = {orb.get('e', np.nan):.3f}, "
        f"i = {orb.get('inc_deg', np.nan):.2f} deg, Omega = {orb.get('om_deg', np.nan):.1f} deg, "
        f"omega = {orb.get('w_deg', np.nan):.1f} deg, M = {orb.get('ma_deg', np.nan):.1f} deg",
        f"- Epoch (TDB JD) = {orb.get('epoch_jd_tdb', np.nan):.4f}; "
        f"RMS = {orb.get('rms_arcsec', np.nan):.3f}\"; "
        f"max residual = {orb.get('max_residual_arcsec', np.nan):.3f}\"; "
        f"reduced chi2 = {orb.get('reduced_chi2', np.nan):.2f}; "
        f"condition number = {orb.get('condition_number', np.nan):.3g}",
        f"- Arc: {cand['n_detections']} detections, {cand['n_nights']} nights, "
        f"{orb.get('baseline_days', np.nan):.2f} days; {cand['n_diff']} difference-image detections.",
        "",
        "## Known-object elimination evidence",
        "",
        f"- JPL Horizons queried: {hor.get('n_queried', 0)} designations; "
        f"accepted match: {hor.get('accepted', False)}; "
        f"closest: {hor['best']['designation'] if hor.get('best') else 'none'} "
        f"(mean sep {hor['best']['mean_sep_arcsec'] if hor.get('best') else '—'}\").",
        f"- MPC Check Near-Duplicates: {cnd.get('n_matches', 0)} matches at "
        f"<=60 s / <=12\"; designations: {cnd.get('designations', [])}.",
        f"- Independent survey cross-check: MPC/ATLAS/PS1 matches: "
        f"{cross.get('mpc_cnd_atlas_and_surveys', {}).get('designations', [])}.",
        "",
        "## Score components",
        "",
        json.dumps(comp, indent=2),
        "",
        "## Raw FITS provenance (SHA-256)",
        "",
        "| obsid | product | SHA-256 | URL |",
        "| --- | --- | --- | --- |",
    ]
    for pr in provenance_rows[:30]:
        lines.append(f"| {pr['obsid']} | {pr['product']} | `{pr['sha256'][:16]}...` | {pr['url']} |")
    lines += [
        "",
        "## Verification status",
        "",
        "An unmatched object is a candidate, not a discovery. Confirmation requires "
        "independent astrometric recovery, orbital consistency and MPC review "
        "(MPC archival verification required since 2026-12-11).",
    ]
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{cand['candidate_id']}.md"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=str(RESULTS / "dossiers"))
    ap.add_argument("--ades", default=str(RESULTS / "ades_draft.psv"))
    args = ap.parse_args()
    links = _load_all_links()
    unmatched = [c for c in links if c["status"] != "known_object_match"]
    print(f"Loaded {len(links)} orbit-linked candidates ({len(unmatched)} unmatched)", flush=True)
    ades_rows = []
    summaries = []
    for cand in unmatched:
        gates = _candidate_rank(cand)
        fid = cand["field_rank"]
        manifest = json.loads((PROC.parent / "raw/nyenyezi002" / f"field_{fid:02d}/manifest.json").read_text())
        obsids = set(cand["obsids"])
        prov = [r for r in manifest["records"] if r["obsid"] in obsids]
        try:
            cross = check_candidate_cross_survey(cand)
        except Exception as exc:
            cross = {"error": str(exc)}
        p = write_dossier(cand, cross, gates, prov, Path(args.out_dir))
        ades_rows.extend(candidate_to_ades_rows(cand, trk_sub=cand["candidate_id"][-6:]))
        summaries.append({
            "candidate_id": cand["candidate_id"],
            "gates_passed": gates[0], "failed_gates": gates[1],
            "rank_score": gates[2], "n_detections": cand["n_detections"],
            "n_nights": cand["n_nights"], "orbit_rms": cand["orbit_solution"]["rms_arcsec"],
            "cross_survey_matches": cross.get("mpc_cnd_atlas_and_surveys", {}).get("designations", []),
            "dossier": str(p),
        })
    if ades_rows:
        write_ades_psv(ades_rows, args.ades)
    (RESULTS / "candidate_catalogue.json").write_text(
        json.dumps({"n_orbit_links": len(links), "n_unmatched": len(unmatched),
                    "candidates": summaries}, indent=2), encoding="utf-8"
    )
    print(f"Wrote {len(summaries)} dossiers, ADES draft {args.ades}", flush=True)
    for s in sorted(summaries, key=lambda x: -x["rank_score"])[:10]:
        print(s, flush=True)


if __name__ == "__main__":
    main()
