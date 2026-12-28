# Science dossier: NY003-ITF-L03

**Status:** `candidate_moving_object` (level 2/5: unmatched detection → candidate moving object → candidate minor planet → independently corroborated candidate → officially recognized discovery)
**NOT a discovery, NOT yet a candidate minor planet.** No MPC designation exists in the audited material; authoritative MPC database cross-check and precovery are required.

- ITF temporary designations linked: C12E902, P20SX5J, P20TEsN
- Observatory codes: G96, F52, F52 (Pan-STARRS F51/F52, Mt Lemmon G96)
- Distinct nights: 3; observations: 9; baseline: 26.99 d
- Preliminary two-body orbit: a = 2.2266 au, e = 0.1966, i = 3.709°, Ω = 179.58°, ω = 169.02°, M = 16.11° (epoch TDB JD 2458757.90750)
- Astrometric RMS = 0.319"; max residual = 0.552"; reduced χ² = 0.83; condition number = 2.01e+05

## Observation records and astrometric residuals

| JD (UTC) | RA (deg) | Dec (deg) | mag | band | obscode | ITF desig | O−C (arcsec) | topocentric Δ (au) |
| ---: | ---: | ---: | ---: | --- | --- | --- | ---: | ---: |
| 2458757.90670 | 18.3031250 | 5.7295278 | 20.1 | G | G96 | C12E902 | 0.049 | 0.823 |
| 2458757.91186 | 18.3021250 | 5.7288333 | 20.9 | G | G96 | C12E902 | 0.185 | 0.823 |
| 2458757.91701 | 18.3011250 | 5.7280000 | 21.1 | G | G96 | C12E902 | 0.269 | 0.823 |
| 2458757.92216 | 18.3000417 | 5.7273056 | 20.9 | G | G96 | C12E902 | 0.045 | 0.823 |
| 2458779.86918 | 14.1171208 | 2.7205806 | 21.3 | w | F52 | P20SX5J | 0.055 | 0.862 |
| 2458779.88073 | 14.1151042 | 2.7193056 | 21.2 | w | F52 | P20SX5J | 0.072 | 0.862 |
| 2458784.87422 | 13.3770917 | 2.2022389 | 21.8 | w | F52 | P20TEsN | 0.542 | 0.885 |
| 2458784.88531 | 13.3752625 | 2.2012722 | 21.6 | w | F52 | P20TEsN | 0.457 | 0.885 |
| 2458784.89635 | 13.3736375 | 2.2001389 | 21.5 | w | F52 | P20TEsN | 0.552 | 0.885 |

## Known-object elimination evidence

- JPL SBDB H ≤ 20 (1,517,131 elements) → 12 Horizons queries; accepted known-object match: **False**.
- MPC CND: 9 exact self-matches to the published ITF observations; 0 matches to official numbered/provisional designations.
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
