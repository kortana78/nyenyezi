"""Generate the reproducible NYENYEZI-002 discovery notebook."""
from pathlib import Path
import nbformat as nbf

nb = nbf.v4.new_notebook()
cells = []

cells.append(nbf.v4.new_markdown_cell("""# NYENYEZI-002 — Active Archival Search for Unreported Asteroids

Founder and research lead: **Isaac Kaimfa**.

This notebook documents the end-to-end NYENYEZI-002 discovery pipeline built on
the validated ASTRA-001 baseline. All data are authentic public astronomical
archives (IRSA ZTF, JPL SBDB/Horizons, MPC, MAST Pan-STARRS DR2).

**No candidate is claimed as a discovery on the basis of a catalogue non-match
or model score alone.**
"""))

cells.append(nbf.v4.new_code_cell("""import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path.cwd()
assert (ROOT / 'configs/nyenyezi002.yaml').exists(), 'Run from the nyenyezi repository root'
catalogue = json.loads((ROOT / 'results/NYENYEZI-002/search_field_catalogue.json').read_text())
print('Selected fields:', catalogue['field_count'])
pd.DataFrame([{k: v for k, v in f.items() if k in ('rank','ra_deg','dec_deg','dominant_subfield','n_exposures_subfield','n_nights','baseline_days','median_seeing_arcsec','median_maglimit','total_score')} for f in catalogue['fields']]).head(10)
"""))

cells.append(nbf.v4.new_markdown_cell("""## Phase 1 — Field selection

`scripts_nyenyezi002_select_fields.py` queries real IRSA ZTF metadata over a
54-point ecliptic grid and scores cadence, quality, depth, Gaia DR3 crowding and
Pan-STARRS DR2 coverage. Re-running with the cached grid takes seconds; delete
`results/NYENYEZI-002/field_selection_grid_cache.json` to re-query IRSA.
"""))
cells.append(nbf.v4.new_code_cell("""!python scripts_nyenyezi002_select_fields.py --max-select 15
"""))

cells.append(nbf.v4.new_markdown_cell("""## Phase 2 — Individual-exposure science + difference imaging

Each selected field is reduced exposure by exposure (no co-adding). The ZTF
difference image `scimrefdiffimg.fits.fz` removes static stars and cuts source
contamination by roughly an order of magnitude. Every file is registered with
SHA-256 provenance in `data/raw/nyenyezi002/field_XX/manifest.json`.
"""))
cells.append(nbf.v4.new_code_cell("""!python scripts_nyenyezi002_search_fields.py --fields 1-5 --max-exposures 15

f1 = pd.read_csv('data/processed/nyenyezi002/field_01/image_qc.csv')
print('Field 01 exposures:', len(f1), 'nights:', len(np.floor(f1.mid_exposure_mjd - 0.5).unique()))
f1[['obsid','mid_exposure_mjd','seeing','maglimit','n_sci_detections','n_diff_detections']].head()
"""))

cells.append(nbf.v4.new_markdown_cell("""## Phase 3 — Improved trajectory association (ablation vs ASTRA-001)

The V2 association adds motion-significance gating, velocity-hypothesis
deduplication, time-dependent search radii, acceleration-aware quadratic fits,
astrometric uncertainty weighting, photometric/morphological QC and global
conflict resolution. The ablation below runs on the identical ASTRA-001
detection catalogue with authoritative Horizons ground truth.
"""))
cells.append(nbf.v4.new_code_cell("""!python scripts_nyenyezi002_ablate_association.py
ablation = json.loads(Path('results/NYENYEZI-002/association_ablation.json').read_text())
pd.DataFrame(ablation['results'])[['name','n_tracklets','n_known_object_tracklets','purity','pair_recall']]
"""))

cells.append(nbf.v4.new_markdown_cell("""## Phases 4–5 — Known-object elimination and hard-gate ranking

SBDB H≤20 two-body prefilter (1,517,131 asteroids) → tracklet-proximate
shortlist → authoritative JPL Horizons ephemerides at exact mid-exposure times
→ MPC Check Near-Duplicates across all published MPC observations. Hard
scientific quality gates are applied before any score.
"""))
cells.append(nbf.v4.new_code_cell("""!python scripts_nyenyezi002_analyze_fields.py --fields 1-5
!python scripts_nyenyezi002_link_nights.py --fields 1-5
"""))

cells.append(nbf.v4.new_markdown_cell("""## Phases 6–9 — Cross-survey precovery, orbital solutions, gallery, ADES draft

Cross-night links are fitted with a range-seeded Cartesian two-body orbit
determination (`astra/tracking/cross_night.py`) and checked against Pan-STARRS
DR2, earlier ZTF exposures and MPC/ATLAS observations. Draft ADES 2022 PSV
files are prepared for human review only; MPC archival policy requires
submitter verification and staff review before any submission.
"""))
cells.append(nbf.v4.new_code_cell("""!python scripts_nyenyezi002_make_gallery.py --top 10
from IPython.display import Image, display
imgs = sorted(Path('results/NYENYEZI-002/gallery').glob('*.png'))
if imgs:
    display(Image(str(imgs[0])))
else:
    print('No gate-passing candidate gallery images yet; see campaign analysis.')
"""))

nb['cells'] = cells
nb['metadata'] = {
    'kernelspec': {'display_name': 'Python 3', 'language': 'python', 'name': 'python3'},
    'language_info': {'name': 'python'},
}
out = Path('notebooks/NYENYEZI-002.ipynb')
out.parent.mkdir(parents=True, exist_ok=True)
nbf.write(nb, out)
print('wrote', out)
