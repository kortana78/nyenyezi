"""NYENYEZI-004: science dossiers for the three unmatched multi-night ITF
linkages found by the completed NYENYEZI-003 ITF-only search.

Strict taxonomy: these are candidate moving objects, NOT candidate minor
planets and NOT discoveries. They require authoritative MPC cross-checking
against current official designations and precovery before promotion.

Usage:
    python scripts_nyenyezi004_itf_dossiers.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from astra.ingestion.mpc_itf import parse_obs80_line
from astra.orbit.kepler import predict_topocentric
from astra.tracking.astrometry import angular_separation_arcsec

SRC = Path("results/NYENYEZI-003/itf_only_eliminated.json")
OUT = Path("results/NYENYEZI-004/dossiers")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    cands = json.loads(SRC.read_text(encoding="utf-8"))
    index = []
    for n, c in enumerate(cands, 1):
        cid = f"NY003-ITF-L{n:02d}"
        recs = [r for line in c["obs80"] if (r := parse_obs80_line(line)) is not None]
        jds = np.array([r["jd"] for r in recs])
        ra = np.array([r["ra_deg"] for r in recs])
        dec = np.array([r["dec_deg"] for r in recs])
        orb = c["orbit"]
        pra, pdec, delta = predict_topocentric(
            orb["a_au"], orb["e"], orb["inc_deg"], orb["om_deg"], orb["w_deg"],
            orb["ma_deg"], orb["epoch_jd_tdb"], jds,
        )
        res = np.asarray(angular_separation_arcsec(ra, dec, pra, pdec))
        status = c["status"]
        level = "candidate_moving_object" if status.startswith("unmatched") else status
        lines = [
            f"# Science dossier: {cid}",
            "",
            "**Status:** `candidate_moving_object` (level 2/5: unmatched detection → candidate moving object → candidate minor planet → independently corroborated candidate → officially recognized discovery)",
            "**NOT a discovery, NOT yet a candidate minor planet.** No MPC designation exists in the audited material; authoritative MPC database cross-check and precovery are required.",
            "",
            f"- ITF temporary designations linked: {', '.join(c['designations'])}",
            f"- Observatory codes: {', '.join(c['obscodes'])} (Pan-STARRS F51/F52, Mt Lemmon G96)",
            f"- Distinct nights: {c['n_nights']}; observations: {len(recs)}; baseline: {c['baseline_days']:.2f} d",
            f"- Preliminary two-body orbit: a = {orb['a_au']:.4f} au, e = {orb['e']:.4f}, "
            f"i = {orb['inc_deg']:.3f}°, Ω = {orb['om_deg']:.2f}°, ω = {orb['w_deg']:.2f}°, "
            f"M = {orb['ma_deg']:.2f}° (epoch TDB JD {orb['epoch_jd_tdb']:.5f})",
            f"- Astrometric RMS = {orb['rms_arcsec']:.3f}\"; max residual = {orb['max_residual_arcsec']:.3f}\"; "
            f"reduced χ² = {orb['reduced_chi2']:.2f}; condition number = {orb['condition_number']:.3g}",
            "",
            "## Observation records and astrometric residuals",
            "",
            "| JD (UTC) | RA (deg) | Dec (deg) | mag | band | obscode | ITF desig | O−C (arcsec) | topocentric Δ (au) |",
            "| ---: | ---: | ---: | ---: | --- | --- | --- | ---: | ---: |",
        ]
        for r, o, d, pr, pd in zip(recs, ra, dec, pra, pdec):
            mag = f"{r['mag']:.1f}" if r["mag"] is not None else "—"
            sep = float(angular_separation_arcsec(o, d, pr, pd))
            lines.append(
                f"| {r['jd']:.5f} | {o:.7f} | {d:.7f} | {mag} | {r['mag_band'] or '—'} | "
                f"{r['obscode']} | {r['packed_desig']} | {sep:.3f} | {delta[recs.index(r)]:.3f} |"
            )
        lines += [
            "",
            "## Known-object elimination evidence",
            "",
            f"- JPL SBDB H ≤ 20 (1,517,131 elements) → {c['horizons']['n_queried']} Horizons queries; "
            f"accepted known-object match: **{c['horizons']['accepted']}**.",
            f"- MPC CND: {c['cnd']['n_matches']} exact self-matches to the published ITF observations; "
            f"{c['cnd'].get('n_official_designation_matches', 0)} matches to official numbered/provisional designations.",
            "- FITS image cutouts: not produced for these links because the underlying images are "
            "Pan-STARRS/G96 ITF archive observations, not ZTF FITS files held locally; "
            "cutouts must be retrieved from MAST/G96 if the candidate survives MPC cross-checking.",
            "",
            "## Independent verification required",
            "",
            "1. Query the current MPC database / MPChecker for these sky positions and dates to "
            "determine whether the tracklets have since been linked to an official designation.",
            "2. Search Pan-STARRS DR2, ATLAS, and ZTF precovery at the propagated ephemeris "
            "with uncertainty envelopes.",
            "3. Obtain at least one independent follow-up epoch and a planetary-perturbed orbit fit.",
            "4. Only after authoritative MPC confirmation may an ADES report be considered.",
            "",
            "## Reproducibility",
            "",
            "- Link source: `results/NYENYEZI-003/itf_only_candidates.json`",
            "- Elimination: `results/NYENYEZI-003/itf_only_eliminated.json`",
            "- Computation log: `results/NYENYEZI-004/itf_only_computation_stdout.log`",
        ]
        p = OUT / f"{cid}.md"
        p.write_text("\n".join(lines) + "\n", encoding="utf-8")

        # Sky trajectory + residual plot.
        fig, axes = plt.subplots(1, 2, figsize=(10, 4))
        cosd = np.cos(np.radians(np.median(dec)))
        x = (ra - ra[0]) * cosd * 3600.0
        y = (dec - dec[0]) * 3600.0
        xp = (pra - ra[0]) * cosd * 3600.0
        yp = (pdec - dec[0]) * 3600.0
        axes[0].plot(xp, yp, "k-", lw=1, label="preliminary orbit")
        axes[0].scatter(x, y, c=jds - jds[0], cmap="viridis", s=25, zorder=3)
        axes[0].set_xlabel("ΔRA cos δ (arcsec)")
        axes[0].set_ylabel("ΔDec (arcsec)")
        axes[0].set_title(f"{cid}: sky trajectory")
        axes[0].legend(fontsize=8)
        axes[1].axhline(0, color="k", lw=0.6)
        axes[1].plot(jds - jds[0], res, "o-", ms=4)
        axes[1].set_xlabel("Days from first observation")
        axes[1].set_ylabel("O−C residual (arcsec)")
        axes[1].set_title(f"RMS = {orb['rms_arcsec']:.3f}\"")
        fig.tight_layout()
        fig.savefig(OUT / f"{cid}_trajectory.png", dpi=120)
        plt.close(fig)
        index.append({
            "candidate_id": cid,
            "designations": c["designations"],
            "obscodes": c["obscodes"],
            "nights": c["n_nights"],
            "rms_arcsec": orb["rms_arcsec"],
            "a_au": orb["a_au"],
            "e": orb["e"],
            "horizons_accepted": c["horizons"]["accepted"],
            "official_cnd_matches": c["cnd"].get("n_official_designation_matches", 0),
            "status": level,
            "dossier": str(p),
        })
    (OUT / "index.json").write_text(json.dumps(index, indent=2), encoding="utf-8")
    print("wrote", len(index), "dossiers to", OUT)


if __name__ == "__main__":
    main()
