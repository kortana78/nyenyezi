"""NYENYEZI-002 Phase 8: candidate cutout gallery from original survey FITS.

Produces one PNG per top candidate: science-image and difference-image stamps
for every detection, with a marker at the measured centroid. No co-adding or
synthetic image content is used.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from astra.preprocessing.fits_io import load_fits

RAW_ROOT = Path("data/raw/nyenyezi002")


def load_stamp(fits_path: Path, ra: float, dec: float, half_pix: int = 35):
    if not fits_path.exists():
        return None, None
    data, hdr, wcs = load_fits(fits_path)
    x, y = wcs.world_to_pixel_values(ra, dec)
    x, y = float(x), float(y)
    x0, y0 = int(round(x)) - half_pix, int(round(y)) - half_pix
    h, w = data.shape
    xa, xb = max(0, x0), min(w, x0 + 2 * half_pix)
    ya, yb = max(0, y0), min(h, y0 + 2 * half_pix)
    if xa >= xb or ya >= yb:
        return None, None
    stamp = data[ya:yb, xa:xb]
    return stamp, (x - xa, y - ya)


def make_candidate_figure(cand: dict, out_path: Path) -> bool:
    fid = int(cand["candidate_id"].split("-F")[1].split("-")[0])
    raw = RAW_ROOT / f"field_{fid:02d}"
    n = len(cand["mjds"])
    fig, axes = plt.subplots(2, n, figsize=(2.6 * n, 5.2), squeeze=False)
    for col in range(n):
        obsid = cand["obsids"][col]
        ra, dec = float(cand["ra_deg"][col]), float(cand["dec_deg"][col])
        for row, suffix in enumerate(("sciimg.fits", "scimrefdiffimg.fits.fz")):
            ax = axes[row, col]
            stamp, center = load_stamp(raw / f"{obsid}_{suffix}", ra, dec)
            if stamp is None:
                ax.text(0.5, 0.5, "missing", ha="center", va="center")
                ax.set_axis_off()
                continue
            lo, hi = np.percentile(stamp, [2.0, 99.5])
            span = max(hi - lo, 1e-3)
            disp = np.arcsinh(np.clip((stamp - lo) / span, 0, None))
            ax.imshow(disp, origin="lower", cmap="gray", vmin=0, vmax=np.arcsinh(5))
            if center is not None:
                ax.plot(center[0], center[1], "ro", ms=9, mfc="none", mew=1.3)
            ax.set_title(f"{'SCI' if row == 0 else 'DIFF'} {obsid[4:13]}\nMJD {cand['mjds'][col]:.4f}",
                         fontsize=7)
            ax.set_xticks([])
            ax.set_yticks([])
    fit = cand.get("fit") or cand.get("orbit_solution")
    fit_txt = (
        f"v={fit['speed_arcsec_per_hour']:.1f}\"/h rms={fit['residual_rms_arcsec']:.2f}\""
        if fit and "speed_arcsec_per_hour" in fit else
        (f"orbit rms={fit['rms_arcsec']:.2f}\" a={fit['a_au']:.2f}au" if fit else "")
    )
    fig.suptitle(
        f"{cand['candidate_id']}  n={n} nights={cand.get('n_nights', 1)} "
        f"score={cand.get('rank_score', 0):.3f} {fit_txt}",
        fontsize=10,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.91))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=130)
    plt.close(fig)
    return True


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--analysis", default="results/NYENYEZI-002/campaign_analysis.json")
    ap.add_argument("--out-dir", default="results/NYENYEZI-002/gallery")
    ap.add_argument("--top", type=int, default=10)
    args = ap.parse_args()
    with Path(args.analysis).open("r", encoding="utf-8") as fh:
        data = json.load(fh)
    cands = []
    for fld in data.get("fields", []):
        cands.extend(c for c in fld.get("candidates", []) if c.get("gates_passed"))
    for p in sorted(Path("data/processed/nyenyezi002").glob("field_*/pair_orbit_links.json")):
        d = json.loads(p.read_text(encoding="utf-8"))
        cands.extend(c for c in d.get("links", []) if c.get("status") != "known_object_match")
    cands.sort(key=lambda c: -c.get("rank_score", 0))
    made = 0
    for c in cands[:args.top]:
        p = Path(args.out_dir) / f"{c['candidate_id']}.png"
        if make_candidate_figure(c, p):
            made += 1
            print("wrote", p, flush=True)
    print(f"Generated {made} candidate gallery figures from {len(cands)} gate-passing candidates")


if __name__ == "__main__":
    main()
