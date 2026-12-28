# NYENYEZI-004 Addendum — Completion of the NYENYEZI-003 ITF-Only Cross-Night Search

**Date:** 2026-12-28  
**Supersedes:** pending-status statements in `NYENYEZI-004_final_research_report.md` Sections C, D.3, I and `audit_pending_computation.json` (now marked COMPLETED).  
**Primary artefacts:** `results/NYENYEZI-003/itf_only_candidates.json`, `results/NYENYEZI-003/itf_only_eliminated.json`, `results/NYENYEZI-004/itf_only_computation_stdout.log`, `results/NYENYEZI-004/dossiers/`.

## 1. Completed computation

`python scripts_nyenyezi003_itf_only_search.py --max-seeds 20000 --max-pairs 30000` finished at **2026-12-28 03:21:26 local** after **12,368.9 s (3.44 h)** with ~297 MB RSS. No process remains running.

| Quantity | Measured value |
| --- | ---: |
| Primary ITF tracklet seeds | 20,000 (from 163,560 catalogue) |
| Secondary tracklet pool | 163,343 |
| Phase-space pair candidates (generated in 5.8 s) | 2,521 |
| Pair IOD attempts | 2,521 |
| Pair orbits with RMS ≤ 0.8″ | 325 |
| **Three-night links** | **3** |
| Mean IOD throughput | ≈4.9 s per pair attempt |

## 2. The three preliminary three-night links

| ID | ITF temporary designations | Obscode(s) | Nights | RMS (″) | a (au) | e | i (°) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| NY003-ITF-L01 | P10MLef, P10MV1u, P10MPx3 | F51, F51, F51 | 3 | 0.112 | 2.118 | 0.161 | 4.058 |
| NY003-ITF-L02 | C0WPUF2, P10S2bP, P10Ruly | G96, F51, F51 | 3 | 0.317 | 2.295 | 0.101 | 0.415 |
| NY003-ITF-L03 | C12E902, P20SX5J, P20TEsN | G96, F52, F52 | 3 | 0.319 | 2.227 | 0.197 | 3.709 |

Each link is a genuinely cross-night, cross-tracklet orbital association with sub-arcsecond residuals and plausible main-belt elements, derived from real MPC-published Pan-STARRS (F51/F52) and Mt Lemmon (G96) observations.

## 3. Known-object elimination and classification correction

`scripts_nyenyezi003_eliminate_itf_candidates.py` ran the local 1,517,131-element SBDB H ≤ 20 prefilter, **12 authoritative JPL Horizons queries per link (36 total)**, and MPC CND on every obs80 line:

- **JPL Horizons:** **0/3 links** accepted a known-object match (all 12 shortlisted designations per link rejected at exact-epoch ephemerides).
- **MPC CND:** 10, 10 and 9 exact matches respectively — every one is a **self-match** to the input ITF observation lines (the ITF is itself published in the MPC archive); **0 matches to official numbered/provisional designations**.
- An initial script version incorrectly treated ITF temporary designation self-matches as known-object identifications. The classification logic was corrected to exclude exact input-line self-matches, and `itf_only_eliminated.json` was recomputed from the preserved evidence.

**Strict status for all three links:** `candidate_moving_object` (level 2/5) — **unmatched multi-night ITF linkages requiring authoritative MPC database cross-checking and precovery**. They are **not** candidate minor planets, **not** independently corroborated candidates, and **not** discoveries.

## 4. Science dossiers produced

`results/NYENYEZI-004/dossiers/NY003-ITF-L01.md`, `L02.md`, `L03.md` plus `_trajectory.png` plots and `index.json` contain full observation records, O−C residuals, preliminary orbital solutions, known-object elimination evidence, and explicit verification steps. FITS cutouts were **not** fabricated: the underlying exposures are Pan-STARRS/G96 archive images not held locally and must be retrieved from MAST/G96 if a candidate survives MPC cross-checking.

## 5. Impact on the closure conclusions

- **Discovery status remains: 0 confirmed new asteroids, 0 candidate minor planets, 0 officially recognized discoveries.**
- The most important concrete outcome of the completed ITF-only search is **three sub-arcsecond three-night candidate moving objects** that survived SBDB/Horizons elimination and whose CND hits are only ITF self-matches. Their official-designation status in the current MPC database is the immediate next check.
- The measured runtime (**3.44 h for 2,521 pair IOD attempts**) reinforces the computational-limits analysis: HelioLinC-style O(N log N) clustering and compiled ephemerides are required before the full 163,560-tracklet catalogue can be searched.
- Injection-calibrated completeness (0/6 at fast setting after bias correction) remains the single most important unresolved research problem.
