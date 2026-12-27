"""Unit tests for NYENYEZI-003 orbit-first admissible-region machinery."""

import numpy as np
import pytest

from astra.ingestion.mpc_itf import parse_obs80_line
from astra.orbit.admissible_region import (
    admissible_region, p_chance_alignment, propagate_hypotheses,
    statistical_ranging_refine,
)
from astra.orbit.kepler import predict_topocentric, utc_jd_to_tdb
from astra.tracking.astrometry import angular_separation_arcsec


def test_obs80_itf_parser():
    line = ("     /076k   KB2024 10 11.84637 01 07 09.98 +17 07 14.0"
            "          19.7 GX     N94")
    r = parse_obs80_line(line)
    assert r is not None
    assert r["packed_desig"] == "/076k"
    assert r["obs_type"] == "B"
    assert r["year"] == 2024 and r["month"] == 10
    assert abs(r["ra_deg"] - 16.7915833) < 1e-4
    assert abs(r["dec_deg"] - 17.1205556) < 1e-4
    assert abs(r["mag"] - 19.7) < 1e-6
    assert r["obscode"] == "N94"


def test_admissible_region_contains_true_range_and_is_bound():
    # Generate a same-night pair from a known heliocentric orbit.
    a, e, inc, om, w, ma0 = 2.6, 0.12, 8.0, 40.0, 25.0, 210.0
    jd1, jd2 = 2458782.827013911, 2458782.834386611
    epoch = float(utc_jd_to_tdb(jd1))
    ra1, dec1, d1 = predict_topocentric(a, e, inc, om, w, ma0, epoch, jd1)
    ra2, dec2, d2 = predict_topocentric(a, e, inc, om, w, ma0, epoch, jd2)
    hyps = admissible_region(float(ra1[0]), float(dec1[0]), jd1,
                             float(ra2[0]), float(dec2[0]), jd2)
    assert len(hyps) > 10
    for h in hyps:
        assert 0.3 <= h.a_au <= 60.0 and 0.0 <= h.e <= 0.9
    # True topocentric range at jd1 is ~1.61 au.
    assert min(abs(h.rho_au - 1.61) for h in hyps) < 0.3


def test_propagate_hypotheses_matches_topocentric_ephemeris():
    a, e, inc, om, w, ma0 = 2.6, 0.12, 8.0, 40.0, 25.0, 210.0
    jd1 = 2458782.827013911
    jds = np.array([jd1, jd1 + 0.007, jd1 + 1.0, jd1 + 5.0])
    epoch = float(utc_jd_to_tdb(jd1))
    ra, dec, d = predict_topocentric(a, e, inc, om, w, ma0, epoch, jds)
    from astra.orbit.admissible_region import AdmissibleHypothesis, observer_state
    from astra.tracking.cross_night import radec_to_unit_ecliptic
    from astra.orbit.kepler import elements_to_state
    R, V, t = observer_state(jd1)
    r, v = elements_to_state(a, e, inc, om, w, ma0, epoch, np.array([t]))
    h = AdmissibleHypothesis(float(d[0]), 0.0, np.concatenate([r[0], v[0]]),
                             a, e, inc, om, w, ma0, t, 0.0)
    pred = propagate_hypotheses([h], jds)[0]
    seps = [float(angular_separation_arcsec(pred[i, 0], pred[i, 1], ra[i], dec[i]))
            for i in range(len(jds))]
    assert max(seps) < 1.0


def test_chance_probability_monotonic():
    p1 = p_chance_alignment(1000, 810000.0, 3.0, 3, 40, 200, 4)
    p2 = p_chance_alignment(1000, 810000.0, 3.0, 3, 40, 200, 8)
    p3 = p_chance_alignment(1000, 810000.0, 20.0, 3, 40, 200, 8)
    assert 0.0 < p2 < p1 <= 1.0
    assert p3 > p2
