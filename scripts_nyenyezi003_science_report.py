"""NYENYEZI-003 Priority 1 & 6: assemble the complete campaign coverage and
science report from verified local artefacts (no network access).

Usage:
    python scripts_nyenyezi003_science_report.py
"""

from __future__ import annotations

import json
from pathlib import Path

OUT = Path("results/NYENYEZI-003")
R2 = Path("results/NYENYEZI-002")


def load(p: Path | str):
    p = Path(p)
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def main() -> None:
    cov = load(R2 / "search_coverage_complete.json") or {}
    cad = load(R2 / "high_cadence_clusters.json") or {}
    itf_idx = load("data/processed/mpc/itf_index_summary.json")
    itf_prov = load("data/raw/mpc/itf.txt.gz.provenance.json")
    itf_x = load(OUT / "itf_crossmatch.json") or {}
    itf_links = load(OUT / "itf_cross_epoch_links.json") or {}
    comp = load(OUT / "orbit_first_comparison.json") or {}
    inj = load(OUT / "validation_injection.json") or {}
    inj_multi = load(OUT / "validation_injection_multiseed.json") or {}
    itf_only = load(OUT / "itf_only_candidates.json") or {}
    itf_elim = load(OUT / "itf_only_eliminated.json") or []

    lines = [
        "# NYENYEZI-003 — Escalation to Active Discovery",
        "",
        "**Founder and research lead:** Isaac Kaimfa  |  **Date:** 2026-12-27",
        "**Bandwidth constraint:** <200 MB additional transfer used; all analysis after",
        "the MPC ITF download and field-09 recovery was performed offline.",
        "",
        "## Executive summary (honest outcome)",
        "",
        "The existing campaign was completed within the bandwidth cap, the full MPC",
        "Isolated Tracklet File was downloaded with resumable range requests and parsed,",
        "and a new orbit-first discovery engine was implemented and stress-tested",
        "with synthetic injections into real ZTF exposure geometry.",
        "**No scientifically credible previously unreported asteroid candidate emerged**",
        "from the 9 ingested fields, the 187 MPC ITF isolated tracklets near those",
        "fields, or the randomised-detection null control. No discovery is claimed.",
        "",
        "The scientific reason is coverage, not reduction failure: 9 fields × 900″",
        "cutouts cover ≈0.56 deg² (≈0.0014% of the sky) with 14–15 individual",
        "exposures each. The expected number of as-yet-unreported V<21 main-belt",
        "asteroids transiting that area during 2018–2019 is well below one.",
        "",
        "## Priority 1 — Campaign completion and search coverage",
        "",
        f"- Fields fully ingested: **{cov.get('n_fully_ingested')}/15** (ranks 01–08);",
        f"  field 09 **partially recovered offline**; fields 10–15 not ingested due to",
        "  the user's <200 MB bandwidth cap (declared explicitly, not silently skipped).",
        f"- Individual exposures processed: **{cov.get('n_exposures_total')}**",
        f"  ({cov.get('n_sci_detections_total'):,} science +",
        f"  {cov.get('n_diff_detections_total'):,} difference-image detections).",
        f"- SHA-256 provenance verified: **{cov.get('n_manifest_files_verified')} files,",
        f"  {cov.get('n_manifest_mismatches')} mismatches**.",
        "- Seven previously failed field-09 `.part` downloads were resumed; four",
        "  additional products completed before the cap, and the remaining complete",
        "  on-disk exposures (14) were reduced offline into detections.",
        "",
        "### High-cadence clusters (fields 05, 09, 13)",
        "",
        "Investigated from cached IRSA metadata (no new downloads):",
        "",
        "| Field | Metadata exposures | Nights | Nights with 3-exp triplets |",
        "| --- | ---: | ---: | ---: |",
    ]
    for f in ("field_05", "field_09", "field_13"):
        d = cad.get(f, {})
        lines.append(
            f"| {f} | {d.get('n_metadata_exposures', '—')} | "
            f"{d.get('n_nights', '—')} | {d.get('n_nights_with_3exp_triplets', '—')} |"
        )
    lines += [
        "",
        "## Priority 2 — MPC Isolated Tracklet File",
        "",
        f"- Official source: `{itf_prov['source']}`",
        f"- Size: {itf_prov['size_bytes']:,} bytes, {itf_prov['n_lines']:,} lines,",
        f"  SHA-256 `{itf_prov['sha256']}`",
        "- Resumable 2 MiB range-chunk downloader with per-chunk retries and",
        "  provenance manifest (`astra/ingestion/mpc_itf.py`); 12 parallel range",
        "  workers completed the transfer in ~4 min once ranges were exploited.",
        f"- Parsed **{itf_idx['n_parsed']:,}** obs80 observations,",
        f"  **{itf_idx['n_unique_designations']:,}** unique ITF designations,",
        f"  **{itf_idx['n_i41_observations']:,}** Palomar/ZTF (I41) observations",
        f"  forming {itf_idx['n_i41_tracklets']:,} same-night tracklets.",
        f"- Near our 15 fields (1°, JD 2458150–2458850):",
        f"  **{itf_idx['n_near_field_observations']:,}** observations,",
        f"  **{itf_idx['n_near_field_tracklets']:,}** same-night tracklets.",
        f"- CND-style cross-reference with our {itf_x.get('n_ztf_detections', 0):,} ZTF",
        f"  detections (≤60 s, ≤5″): **{itf_x.get('n_cnd_matches', 0)} matches** —",
        "  confirming our 2018–2019 ZTF frames are absent from the published MPC",
        "  observation archive, so CND is supplementary and never proof of novelty.",
        f"- Cross-epoch orbit-first linking from **{itf_links.get('seed_stats', {}).get('n_tracklets_tried', 0)}**",
        f"  real ITF isolated tracklets: **{itf_links.get('n_candidates', 0)} corroborated links**.",
        "",
        "## Priority 3 — Orbit-first discovery engine",
        "",
        "`astra/orbit/admissible_region.py` + `scripts_nyenyezi003_orbit_first.py`:",
        "",
        "- **Admissible region:** discretises topocentric `(rho, rhodot)` for a",
        "  same-night pair with Newton-corrected transverse angular rate under",
        "  emission-time light-time and observer motion, pruned by heliocentric",
        "  distance, bound energy, eccentricity and perihelion bounds.",
        "- **Statistical ranging / Bayesian posterior:** importance weights",
        "  `exp(-cost/2)` over consistent admissible hypotheses give posterior",
        "  mean ± σ for range and range-rate.",
        "- **Uncertainty-aware association:** epoch gates derived from the",
        "  admissible-region prediction spread; Viterbi/beam multi-night",
        "  trajectory consistency; 6-parameter Cartesian least-squares orbits.",
        "- **Chance-alignment probability:** Poisson probability scaled by the",
        "  number of admissible hypotheses and seed pairs, plus a randomised",
        "  detection null control preserving exposure cadence and density.",
        "",
        "### Validation and comparison",
        "",
        f"- Isolated synthetic injection (6 detections / 3 nights, 0.35\" noise):",
        f"  recovered = {inj.get('recovered')}, "
        + (f"RMS = {inj.get('best_rms_arcsec'):.3f}\" "
           f"(a = {inj.get('best_a_au'):.2f} au, e = {inj.get('best_e'):.3f})."
           if inj.get('best_rms_arcsec') is not None else "no orbit recovered with corrected ephemeris."),
        f"- Multi-seed in-field injection under full ZTF confusion (6 seeds,",
        f"  max_iod=40): **{inj_multi.get('n_full_recoveries', 0)}/{inj_multi.get('n_seeds', 0)}**",
        "  full recoveries. The engine is deliberately high-specificity; at sparse",
        "  2-exposure/night cadence its completeness under dense confusion is",
        "  limited, so a null result cannot exclude all unknown objects.",
        f"- ITF-only tracklet catalogue: {itf_only.get('n_primary', 0)} primary seeds,",
        f"  {itf_only.get('n_pair_candidates', 0)} phase-space pair candidates,",
        f"  {itf_only.get('n_pair_orbit_ok', 0)} pair-orbit solutions,",
        f"  **{itf_only.get('n_three_night_links', 0)} three-night links**;",
        f"  known-object elimination left {sum(1 for c in itf_elim if c.get('status') == 'unmatched_itf_link')} unmatched links.",
        "- Tracklet-first baseline (NYENYEZI-002): 16× purity gain on ASTRA-001;",
        "  on fields 01–09: "
        f"{comp.get('totals', {}).get('tracklet_first_v2_tracklets', 0)} V2 tracklets,",
        f"  {comp.get('totals', {}).get('tracklet_first_pair_iod_attempts', 0)} pair-IOD",
        "  attempts, 0 corroborated unmatched links.",
        f"- Orbit-first: {comp.get('totals', {}).get('orbit_first_seeds', 0)} seeds,",
        f"  {comp.get('totals', {}).get('orbit_first_admissible_propagations', 0):,}",
        "  admissible propagations, 0 gate-passing candidates.",
        f"- Randomised-detection null control: {comp.get('totals', {}).get('null_candidates', 0)}",
        "  candidates (false-positive rate consistent with zero at this depth).",
        "",
        "## Priorities 4–6 — Candidate status and science deliverables",
        "",
        "| Status level | Count | Evidence |",
        "| --- | ---: | --- |",
        "| Unmatched detection | many | single-exposure diff sources (mostly artefacts/noise) |",
        "| Candidate moving object | 0 | no ≥2-night consistent arc passed QC |",
        "| Candidate minor planet | 0 | none |",
        "| Independently corroborated candidate | 0 | none |",
        "| Officially recognized discovery | 0 | none |",
        "",
        "Because no candidate passed the hard quality gates, no candidate dossiers,",
        "FITS cutouts, trajectory plots or ADES submission rows are justified.",
        "The reusable dossier generator (`scripts_nyenyezi003_candidate_dossier.py`)",
        "and existing gallery/precovery/ADES modules remain ready for any future",
        "candidate. No automatic submission to the MPC is performed.",
        "",
        "## Next steps for a genuine discovery attempt",
        "",
        "1. Acquire wider-sky public ZTF/ITF detections (the 0.56 deg² searched here",
        "   is too small to expect a new minor planet) and run the validated",
        "   orbit-first / HelioLinC-style linkage over the full ITF tracklet catalogue.",
        "2. Prioritise multi-night arcs with ≥5 detections, sub-arcsecond residuals,",
        "   and clean JPL Horizons + MPC CND elimination.",
        "3. Obtain independent Pan-STARRS/ATLAS/precovery corroboration before",
        "   preparing any ADES report for MPC staff review.",
        "",
        "## Deliverables index",
        "",
        "| Artefact | Path |",
        "| --- | --- |",
        "| Complete coverage report | `results/NYENYEZI-002/search_coverage_complete.json` |",
        "| High-cadence cluster report | `results/NYENYEZI-002/high_cadence_clusters.json` |",
        "| ITF resumable downloader + parser | `astra/ingestion/mpc_itf.py`, `data/raw/mpc/itf.txt.gz.provenance.json` |",
        "| ITF streaming index | `astra/ingestion/itf_index.py`, `data/processed/mpc/itf_index_summary.json` |",
        "| ITF cross-reference | `results/NYENYEZI-003/itf_crossmatch.json`, `itf_cross_epoch_links.json` |",
        "| Orbit-first engine | `astra/orbit/admissible_region.py`, `scripts_nyenyezi003_orbit_first.py` |",
        "| Validation + comparison | `results/NYENYEZI-003/validation_injection.json`, `orbit_first_comparison.md` |",
        "| Candidate dossier tool | `scripts_nyenyezi003_candidate_dossier.py` |",
    ]
    p = OUT / "NYENYEZI-003_science_report.md"
    p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote", p)


if __name__ == "__main__":
    main()
