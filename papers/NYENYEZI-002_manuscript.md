# NYENYEZI-002: Active Archival Search for Unreported Moving Solar-System Objects

**Research lead:** Isaac Kaimfa (NYENYEZI)  
**Status:** Working manuscript — initial campaign (Phases 1–3 measured; Phases 4–8 in progress)  
**Data:** Public Caltech/IPAC-IRSA ZTF science and difference-image cutouts; NASA/JPL SBDB and Horizons; IAU MPC CND; MAST Pan-STARRS DR2

---

## Abstract (draft)

ASTRA-001 demonstrated end-to-end recovery of three numbered main-belt asteroids
from public ZTF cutouts with 0.517″ mean astrometric residual against JPL
Horizons, but exposed a severe association precision problem: 3,730 naive
3-point linear tracklets yielded only one known-object match (0.027% purity).
NYENYEZI-002 transitions from known-object recovery to an active search for
previously unreported moving objects. A metadata-driven field-selection
algorithm ranks ecliptic ZTF subfields on cadence, depth, seeing, crowding and
independent-survey coverage. Individual (never co-added) science and
reference-subtracted difference exposures are processed with ZTF bad-pixel
masks and SEP. An improved, acceleration-aware, uncertainty-weighted
association algorithm raises known-object tracklet purity by a factor of 16 at
unchanged recall on the identical ASTRA-001 dataset. Known-object elimination
combines two-body propagation of 1,517,131 JPL SBDB H≤20 asteroid elements,
authoritative JPL Horizons ephemerides at exact mid-exposure times, and MPC
Check Near-Duplicates against the published observation archive. Hard
scientific quality gates precede a transparent weighted candidate ranking.
Results of the initial 15-field campaign and any precovery/orbital follow-up
will be reported here.

## 1. Motivation and scope

The goal is a scientifically credible, independently corroborated unmatched
asteroid candidate, not a large catalogue of unassociated detections. An
unmatched tracklet is a *candidate*, never a discovery; official designation
requires MPC confirmation and verification (MPC archival policy, 2026-12-11).

## 2. Field selection (Phase 1)

Ecliptic grid of 54 positions; real IRSA ZTF IBE science metadata in MJD
2458200–2458800. Weighted components: cadence (0.30), image quality (0.25),
depth (0.15), Gaia DR3 crowding (0.15), independent survey coverage (0.15).
Minimum separation 5°. 15 fields selected; catalogue in
`results/NYENYEZI-002/search_field_catalogue.json`.

## 3. Data reduction (Phase 2)

For each selected field we retrieve per-exposure `sciimg.fits`, `mskimg.fits`,
and `scimrefdiffimg.fits.fz` server-side cutouts (900″), preserving original
full-quadrant WCS and SHA-256 provenance. Each exposure is processed
independently at mid-exposure MJD `OBSJD + EXPTIME/(2×86400)`. Source extraction
uses SEP with ZTF mask bits (ZSDS §10.3), cosmic-ray screening and a 0.35″
astrometric systematic floor. Difference-image extraction removes static stars
and yields an order-of-magnitude reduction in contaminating detections.

## 4. Improved trajectory association (Phase 3)

We document the ASTRA-001 failure mode and each V2 improvement with a
controlled ablation on the identical 83,018-detection ASTRA-001 catalogue
(`results/NYENYEZI-002/association_ablation.json`). Measured purity improves from
0.00027 to 0.00431 at identical pair recall 0.60; removing photometric QC
degrades purity to 0.00106, demonstrating that morphological and photometric
consistency is the dominant discriminator. We explicitly do not relax
thresholds to inflate candidate counts.

## 5. Known-object elimination (Phase 4)

Multi-stage elimination:
1. Keplerian + topocentric two-body prefilter over 1,517,131 JPL SBDB asteroids
   with H ≤ 20 (5° cone to accommodate multi-year planetary perturbations).
2. Tracklet-proximate shortlist and authoritative JPL Horizons ephemerides at
   exact mid-exposure epochs for observatory 675; χ² includes per-detection
   SEP uncertainty, Horizons 3σ/√3 and a 0.5″ systematic floor.
3. MPC CND query of obs80-formatted detections at ≤60 s and ≤10″ against all
   published MPC astrometry (independent of H or orbital class).

## 6. Ranking and quality gates (Phase 5)

Hard gates (nights, detections, reduced χ², residual RMS, motion significance,
SNR, astrometric precision, difference-image support, Horizons/CND elimination)
are applied before a transparent weighted score. No machine-learning confidence
score can override contradictory astronomical evidence.

## 7. Campaign results, precovery and orbital solutions (Phases 6–8)

**Initial campaign null result (2026-12-27):** 8 ranked fields, 120 individual
exposures, 97,929 science and 19,048 difference-image detections. No credible
multi-night unmatched asteroid candidate passed the hard quality gates; no
discovery is claimed. V2 tracklets (95 in fields 01–07) were single-night
chance star alignments rejected by Horizons/CND. A two-detection nightly pair
+ cross-night orbit screen in the richest field (field 05: 398 science-
coincident diff pairs, 6,000 physically screened pair combinations) produced
zero corroborated orbit links.

Continuous quality control confirms the astrometry: among 72 H≤20 known
objects queried with authoritative Horizons across fields 01–07, 5 were
recovered at ≥2 epochs (10 detections, mean residual 0.407″, median 0.323″,
V ≈ 21.3–21.8). No candidate dossiers, gallery figures, orbital solutions or
ADES rows were generated without a vetted candidate. Systematic expansion
(high-cadence clustered nights in fields 05/09/13, completion of fields 09–15,
and ITF-seeded cross-night linking) is documented in
`results/NYENYEZI-002/campaign_report.md`.

## 8. Reporting and archival-submission requirements (Phase 9)

Draft ADES 2022 PSV files are generated by `astra/reporting/ades.py` for human
review only. Per current MPC documentation (2026-12-27), public-archive
submissions require MPC submitter verification, prioritisation of
scientifically interesting objects, and staff review; submissions may be
declined. **No automatic submission is performed.**

## 9. Reproducibility

All scripts, configurations, manifests, cached ephemerides, candidate dossiers
and notebooks are versioned in the NYENYEZI repository. Large FITS cutouts
are excluded from git but registered with SHA-256 digests in per-field manifests.
