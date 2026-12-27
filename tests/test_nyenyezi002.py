"""Unit tests for NYENYEZI-002 association, ranking, selection and reporting."""

import numpy as np
import pytest

from astra.core.provenance import ObservationRecord
from astra.ranking.candidate_rank import RankedCandidate, RankingConfig, apply_quality_gates, compute_rank
from astra.reporting.ades import candidate_to_ades_rows, mjd_to_ades_utc
from astra.selection.field_selection import select_cadence_exposures
from astra.tracking.association_v2 import AssociationConfig, TrajectoryFit, fit_trajectory, make_tracklet
from astra.validation.mpc_cnd import format_obs80, mjd_to_obs80_date, parse_obs80_designation


def _rec(mjd: float, idx: int) -> ObservationRecord:
    return ObservationRecord(
        filefracday=f"20180411{467847 + idx:06d}", field=535, ccdid=11, qid=3,
        filtercode="zr", imgtypecode="o", obsdate="2018-04-11", obsjd=mjd + 2400000.5,
        exptime=30.0, ra=253.8, dec=8.7, crval1=253.7, crval2=8.4,
        crpix1=1340.5, crpix2=1540.5, cd11=-0.0002812, cd12=0.0,
        cd21=0.0, cd22=-0.0002812, infobits=0, seeing=2.0, airmass=1.1, maglimit=20.5,
        pid=1,
    )


def test_observation_date_and_obs80_format():
    date = mjd_to_obs80_date(58219.9678588)
    assert len(date) == 16
    assert date.startswith("2018 04 11.")
    rec = format_obs80(58219.9678588, 253.834, 8.683, desig="ASTRA99", mag=19.5)
    assert len(rec) == 80
    assert rec[14] == "C"
    assert parse_obs80_designation(rec) == "ASTRA99"
    assert "+08 40 58.8" in rec


def test_ades_utc_format():
    s = mjd_to_ades_utc(58219.9678588)
    assert s.startswith("2018-04-11T") and s.endswith("Z")


def test_quadratic_trajectory_fit_recovery():
    rng = np.random.default_rng(42)
    mjds = np.linspace(58200.0, 58200.3, 7)
    sigma = np.full(7, 0.35)
    # tangent-plane coefficients in arcsec & days
    dt = mjds - np.mean(mjds)
    xi = 100.0 + 720.0 * dt + 0.5 * 360.0 * dt ** 2 + rng.normal(0, 0.25, 7)
    eta = -50.0 - 300.0 * dt + 0.5 * 120.0 * dt ** 2 + rng.normal(0, 0.25, 7)
    from astra.tracking.astrometry import tangent_to_sky
    ra, dec = tangent_to_sky(xi, eta, 253.8, 8.7)
    lin = fit_trajectory(mjds, ra, dec, sigma, degree=1)
    quad = fit_trajectory(mjds, ra, dec, sigma, degree=2)
    assert quad.chi2 < lin.chi2
    assert abs(quad.coeff_xi[2] - 360.0) < 30.0
    assert quad.residual_rms_arcsec < 0.5
    p_ra, p_dec = lin.predict(np.array([58200.1, 58200.2]))
    assert len(p_ra) == 2 and len(p_dec) == 2
    p_ra2, _ = quad.predict(np.array([58200.1]))
    assert len(p_ra2) == 1


def test_quality_gates_override_score():
    fit = fit_trajectory(
        np.linspace(58200.0, 58200.2, 4),
        np.array([253.80, 253.801, 253.802, 253.803]),
        np.array([8.70, 8.701, 8.702, 8.703]),
        np.full(4, 0.35), degree=1,
    )
    trk = make_tracklet(
        list(range(4)),
        [{"obsid": f"o{k}", "mid_exposure_mjd": 58200.0 + 0.06 * k,
          "ra": 253.80 + 0.0036 * k, "dec": 8.70 + 0.001 * k,
          "astrometric_sigma_arcsec": 0.35, "snr": 20.0, "mag": 19.5,
          "fwhm_pix": 3.0, "qc_flags": ()} for k in range(4)],
        None, None, 253.8, 8.7, AssociationConfig(),
    )
    assert trk is not None
    cfg = RankingConfig()
    score, comp = compute_rank(trk, cfg, n_diff=4, horizons_min_sep_arcsec=20.0,
                               orbit_ok=True, morphology_ok=True)
    assert 0.0 <= score <= 1.0
    fails = apply_quality_gates(trk, cfg, n_diff=4, n_cnd_matches=1,
                                horizons_max_sep_arcsec=0.5, horizons_reduced_chi2=1.0)
    assert "MPC_CND_near_duplicate_known_object" in fails
    assert "JPL_Horizons_known_object_match" in fails


def test_cadence_selection_prefers_triplets():
    recs = []
    # Night 1: triplet at 0, 20, 40 min; night 2: pair only; night 3: triplet
    for base, n in ((58200.2, 3), (58210.2, 2), (58220.2, 3)):
        for k in range(n):
            recs.append(_rec(base + (k * 20.0) / 1440.0, len(recs)))
    chosen = select_cadence_exposures(recs, max_exposures=9, target_per_night=3)
    nights = {}
    for r in chosen:
        nights.setdefault(int(np.floor(r.mid_exposure_mjd - 0.5)), []).append(r)
    assert len(nights) == 3
    assert max(len(v) for v in nights.values()) == 3


def test_high_cadence_selection_clusters_usable_nights():
    from astra.selection.field_selection import select_high_cadence_exposures
    recs = []
    # 4 clustered nights with triplets + 2 isolated pair-only nights far away.
    for base in (58200.2, 58205.2, 58210.2, 58215.2):
        for k in range(3):
            recs.append(_rec(base + (k * 20.0) / 1440.0, len(recs)))
    for base in (58400.2, 58410.2):
        for k in range(2):
            recs.append(_rec(base + (k * 20.0) / 1440.0, len(recs)))
    chosen = select_high_cadence_exposures(recs, max_exposures=12, max_nights=4)
    nights = sorted({int(np.floor(r.mid_exposure_mjd - 0.5)) for r in chosen})
    assert len(nights) <= 4
    assert max(nights) - min(nights) <= 20


def test_cross_night_iod_recovery():
    from astra.orbit.kepler import predict_topocentric
    from astra.tracking.cross_night import solve_cross_night_orbit

    a, e, i, om, w, ma = 2.65, 0.14, 9.5, 130.0, 210.0, 45.0
    mjds = np.array([58250.20, 58250.23, 58250.26,
                     58280.20, 58280.23, 58280.26,
                     58310.20, 58310.23, 58310.26])
    ra, dec, _ = predict_topocentric(a, e, i, om, w, ma, 2458250.0, mjds + 2400000.5)
    sol = solve_cross_night_orbit(mjds, ra, dec, np.full(len(mjds), 0.35))
    assert sol.success and sol.n_nights == 3
    assert sol.rms_arcsec < 0.1
    assert abs(sol.a_au - a) < 0.05
    assert abs(sol.e - e) < 0.01
    assert abs(sol.inc_deg - i) < 0.2
