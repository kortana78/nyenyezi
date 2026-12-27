"""Generate a reproducible markdown validation report from measured outputs."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd


def render_validation_report(
    metrics_path: str | Path,
    recovery_path: str | Path,
    image_qc_path: str | Path,
    output_path: str | Path,
) -> Path:
    """Render a markdown report using only measured values from disk."""
    metrics = json.loads(Path(metrics_path).read_text(encoding="utf-8"))
    recovery = pd.read_csv(recovery_path)
    qc = pd.read_csv(image_qc_path)
    m = metrics["metrics"]
    summary = pd.DataFrame(metrics["recovered_objects"])
    matched = recovery[recovery["matched"]]

    lines: list[str] = [
        f"# {metrics['experiment_id']} — Scientific Validation Report",
        "",
        "## Experiment configuration",
        "",
        f"- Configuration: `{metrics['config']}`",
        f"- Field centre (ICRS): {metrics['field_center_deg'][0]}, {metrics['field_center_deg'][1]} deg",
        f"- Cutout size: {metrics['cutout_size_arcsec']:.0f} arcsec",
        f"- Public ZTF exposures: {m['n_exposures']}",
        f"- Source detections: {m['n_detections']}",
        f"- Tracklet candidates: {m['n_tracklets']}",
        "",
        "## Data provenance",
        "",
        "All science and mask FITS cutouts were retrieved from Caltech/IPAC IRSA",
        "(`ibe/data/ztf/products/sci`), with source URL, UTC acquisition time and",
        "SHA-256 digest recorded in the accompanying `manifest.json`.",
        f"- Median image background RMS: {qc['global_rms'].median():.2f} ADU",
        f"- Seeing range: {qc['seeing'].min():.2f}–{qc['seeing'].max():.2f} arcsec",
        "",
        "## Known-object elimination",
        "",
        f"JPL SBDB two-body prefilter candidates: {metrics['n_sbdb_candidates']}.",
        f"Authoritative JPL Horizons ephemerides queried: {metrics['n_horizons_ephemerides']}.",
        f"Horizons query failures: {len(metrics['horizons_failures'])}.",
        "",
        "## Measured results",
        "",
        f"- Coarse two-body prefilter candidates (5 deg): {m['n_known_objects_prefilter']}",
        f"- Known objects in cutout & detectable at >=2 epochs: {m['n_known_objects_in_fov']}",
        f"- Known objects recovered (>=2 matched detections): {m['n_known_objects_recovered']}",
        f"- Completeness (in-FOV detectable): {m['completeness_in_fov']:.3f}",
        f"- Recovery fraction over all coarse prefilter objects: {m['completeness_prefilter']:.3f}",
        f"- Tracklets matched to known objects: {m['n_tracklets_matched_known']}/{m['n_tracklets']}",
        f"- Tracklet known-object purity: {m['tracklet_purity']:.3f}",
        f"- Matched detection-epoch pairs: {len(matched)}",
        f"- Mean astrometric residual: {m['mean_astrometric_residual_arcsec']:.3f} arcsec",
        f"  (95% bootstrap CI: {m['residual_ci95_arcsec'][0]:.3f}–{m['residual_ci95_arcsec'][1]:.3f})",
        f"- Median residual: {m['median_astrometric_residual_arcsec']:.3f} arcsec",
        f"- RMS residual: {m['rms_astrometric_residual_arcsec']:.3f} arcsec",
        f"- 95th percentile residual: {m['p95_astrometric_residual_arcsec']:.3f} arcsec",
        "",
    ]
    if len(summary):
        lines += ["### Recovered known objects", "", summary.to_markdown(index=False), ""]
    lines += [
        "## Interpretation and limitations",
        "",
        "1. All recovered objects are **already catalogued** minor planets confirmed",
        "   by JPL Horizons. This experiment demonstrates recovery, not discovery.",
        "2. Two-body propagation of current SBDB elements is inaccurate over the",
        "   8-year baseline to 2018; a 5-degree prefilter plus Horizons confirmation",
        "   prevents false rejection of perturbed objects.",
        "3. Unmatched tracklets are a mixture of chance star alignments, artefacts",
        "   and potentially uncatalogued moving objects; they are **not** discoveries.",
        "4. Completeness is limited by ZTF single-exposure depth and seeing.",
        "",
    ]
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines), encoding="utf-8")
    return out
