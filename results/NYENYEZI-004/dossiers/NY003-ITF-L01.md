# Science dossier: NY003-ITF-L01

**Status:** `candidate_moving_object` (level 2/5: unmatched detection → candidate moving object → candidate minor planet → independently corroborated candidate → officially recognized discovery)
**NOT a discovery, NOT yet a candidate minor planet.** No MPC designation exists in the audited material; authoritative MPC database cross-check and precovery are required.

- ITF temporary designations linked: P10MLef, P10MV1u, P10MPx3
- Observatory codes: F51, F51, F51 (Pan-STARRS F51/F52, Mt Lemmon G96)
- Distinct nights: 3; observations: 10; baseline: 2.04 d
- Preliminary two-body orbit: a = 2.1178 au, e = 0.1611, i = 4.058°, Ω = 217.46°, ω = 3.65°, M = 341.15° (epoch TDB JD 2458578.88233)
- Astrometric RMS = 0.112"; max residual = 0.166"; reduced χ² = 0.10; condition number = 1.52e+04

## Observation records and astrometric residuals

| JD (UTC) | RA (deg) | Dec (deg) | mag | band | obscode | ITF desig | O−C (arcsec) | topocentric Δ (au) |
| ---: | ---: | ---: | ---: | --- | --- | --- | ---: | ---: |
| 2458578.88153 | 192.3549208 | -9.0921167 | 21.3 | w | F51 | P10MLef | 0.096 | 0.803 |
| 2458578.89403 | 192.3521125 | -9.0902250 | 21.4 | w | F51 | P10MLef | 0.077 | 0.803 |
| 2458578.90654 | 192.3493500 | -9.0882667 | 21.6 | w | F51 | P10MLef | 0.176 | 0.803 |
| 2458578.91907 | 192.3464958 | -9.0863500 | 21.5 | w | F51 | P10MLef | 0.113 | 0.803 |
| 2458580.89606 | 191.9309167 | -8.7795111 | 21.3 | w | F51 | P10MV1u | 0.166 | 0.801 |
| 2458580.90790 | 191.9282375 | -8.7776417 | 21.6 | w | F51 | P10MV1u | 0.279 | 0.801 |
| 2458580.91974 | 191.9257125 | -8.7757611 | 21.5 | w | F51 | P10MV1u | 0.128 | 0.801 |
| 2458579.90950 | 192.1380292 | -8.9332361 | 21.5 | w | F51 | P10MPx3 | 0.023 | 0.802 |
| 2458579.92194 | 192.1353167 | -8.9312556 | 21.6 | w | F51 | P10MPx3 | 0.278 | 0.802 |
| 2458579.93438 | 192.1324833 | -8.9293083 | 21.5 | w | F51 | P10MPx3 | 0.091 | 0.802 |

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
