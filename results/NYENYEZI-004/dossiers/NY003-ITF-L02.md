# Science dossier: NY003-ITF-L02

**Status:** `candidate_moving_object` (level 2/5: unmatched detection → candidate moving object → candidate minor planet → independently corroborated candidate → officially recognized discovery)
**NOT a discovery, NOT yet a candidate minor planet.** No MPC designation exists in the audited material; authoritative MPC database cross-check and precovery are required.

- ITF temporary designations linked: C0WPUF2, P10S2bP, P10Ruly
- Observatory codes: G96, F51, F51 (Pan-STARRS F51/F52, Mt Lemmon G96)
- Distinct nights: 3; observations: 10; baseline: 21.09 d
- Preliminary two-body orbit: a = 2.2946 au, e = 0.1006, i = 0.415°, Ω = 330.38°, ω = 302.94°, M = 63.69° (epoch TDB JD 2458731.83441)
- Astrometric RMS = 0.317"; max residual = 0.490"; reduced χ² = 0.82; condition number = 2.33e+05

## Observation records and astrometric residuals

| JD (UTC) | RA (deg) | Dec (deg) | mag | band | obscode | ITF desig | O−C (arcsec) | topocentric Δ (au) |
| ---: | ---: | ---: | ---: | --- | --- | --- | ---: | ---: |
| 2458731.83361 | 353.1130833 | -2.7296667 | 21.4 | G | G96 | C0WPUF2 | 0.130 | 1.213 |
| 2458731.83876 | 353.1118333 | -2.7302222 | 21.5 | G | G96 | C0WPUF2 | 0.292 | 1.213 |
| 2458731.84391 | 353.1106667 | -2.7306111 | 20.7 | G | G96 | C0WPUF2 | 0.130 | 1.213 |
| 2458752.88827 | 348.2910333 | -4.7036083 | 21.4 | w | F51 | P10S2bP | 0.255 | 1.253 |
| 2458752.90113 | 348.2883125 | -4.7047250 | 21.5 | w | F51 | P10S2bP | 0.416 | 1.253 |
| 2458752.91397 | 348.2855208 | -4.7057083 | 21.5 | w | F51 | P10S2bP | 0.036 | 1.253 |
| 2458752.92685 | 348.2827375 | -4.7067222 | 21.4 | w | F51 | P10S2bP | 0.261 | 1.253 |
| 2458732.95880 | 352.8527750 | -2.8359333 | 21.2 | w | F51 | P10Ruly | 0.490 | 1.212 |
| 2458732.97073 | 352.8498333 | -2.8371139 | 21.3 | w | F51 | P10Ruly | 0.272 | 1.212 |
| 2458732.99455 | 352.8439833 | -2.8393472 | 21.4 | w | F51 | P10Ruly | 0.445 | 1.212 |

## Known-object elimination evidence

- JPL SBDB H ≤ 20 (1,517,131 elements) → 12 Horizons queries; accepted known-object match: **False**.
- MPC CND: 10 exact self-matches to the published ITF observations; 0 matches to official numbered/provisional designations.
- FITS image cutouts: not produced for these links because the underlying images are Pan-STARRS/G96 ITF archive observations, not ZTF FITS files held locally; cutouts must be retrieved from MAST/G96 if the candidate survives MPC cross-checking.

## Independent verification required

1. Query the current MPC database / MPChecker for these sky positions and dates to determine whether the tracklets have since been linked to an official designation.
2. Search Pan-STARRS DR2, ATLAS, and ZTF precovery at the propagated ephemeris with uncertainty envelopes.
3. Obtain at least one independent follow-up epoch and a planetary-perturbed orbit fit.
4. Only after authoritative MPC confirmation may an ADES report be considered.

## Reproducibility

- Link source: `results/NYENYEZI-003/itf_only_candidates.json`
- Elimination: `results/NYENYEZI-003/itf_only_eliminated.json`
- Computation log: `results/NYENYEZI-004/itf_only_computation_stdout.log`
