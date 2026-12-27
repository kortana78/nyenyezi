"""Unit tests for provenance, configuration and image-mask handling."""

import hashlib
import json

import numpy as np
import pytest

from astra.core.provenance import DataManifest, ObservationRecord, sha256_file
from astra.detection.sep_detector import estimate_centroid_sigma_arcsec
from astra.preprocessing.fits_io import BAD_PIXEL_MASK_BITS, build_bad_pixel_mask, SOURCE_PIXEL_MASK_BITS


def _sample_row():
    return {
        "filefracday": "20180411467847", "field": "535", "ccdid": "11", "qid": "3",
        "filtercode": "zr", "imgtypecode": "o", "obsdate": "2018-04-11 23:04:23.000+00",
        "obsjd": "2458219.967858800", "exptime": "30.0",
        "ra": "255.9302", "dec": "11.8654",
        "crval1": "255.5769", "crval2": "12.2838",
        "crpix1": "1107.5", "crpix2": "-684.5",
        "cd11": "-2.8129e-04", "cd12": "1.16e-06", "cd21": "-1.10e-06", "cd22": "-2.8128e-04",
        "infobits": "0", "seeing": "3.5", "airmass": "1.08", "maglimit": "20.08",
    }


def test_observation_record_mid_exposure_time():
    rec = ObservationRecord.from_metadata_row(_sample_row())
    assert rec.obsid == "ztf_20180411467847_000535_zr_c11_o_q3"
    # Mid-exposure is start + EXPTIME / 2 = 15 s for a 30 s exposure.
    # JD ~2.46e6 has float64 ULP ~5e-10 d, so use 1e-8 d tolerance.
    assert np.isclose(rec.mid_exposure_jd - rec.obsjd, 15.0 / 86400.0, rtol=0.0, atol=1e-8)
    assert np.isclose(rec.mid_exposure_mjd, 2458219.9678588 - 2400000.5 + 15.0 / 86400.0,
                      rtol=0.0, atol=1e-9)


def test_manifest_and_checksum(tmp_path):
    f = tmp_path / "example.fits"
    payload = b"NYENYEZI synthetic test payload"
    f.write_bytes(payload)
    assert sha256_file(f) == hashlib.sha256(payload).hexdigest()
    manifest = DataManifest(tmp_path / "manifest.json")
    rec = manifest.add_file("obs1", "sciimg.fits", f, "https://example.org/test")
    manifest.save()
    data = json.loads((tmp_path / "manifest.json").read_text(encoding="utf-8"))
    assert data["record_count"] == 1
    assert data["records"][0]["sha256"] == rec.sha256
    assert len(manifest.find("obs1", "sciimg.fits")) == 1
    assert len(manifest.find("obs2")) == 0


def test_ztf_mask_bit_classification():
    sci = np.full((20, 20), 100.0)
    hdr = {"SATURATE": 50000.0}
    msk = np.zeros((20, 20), dtype=np.int32)
    msk[5, 5] = SOURCE_PIXEL_MASK_BITS   # source detection flag: usable
    msk[6, 6] = BAD_PIXEL_MASK_BITS      # bad pixel: excluded
    sci[7, 7] = 55000.0                  # saturated: excluded
    mask, stats = build_bad_pixel_mask(sci, hdr, msk, edge_margin_pix=2)
    assert not mask[5, 5]
    assert mask[6, 6]
    assert mask[7, 7]
    assert mask[0, 0]
    assert stats["ztf_bad_pixel"] == 1
    assert stats["ztf_source_flag"] == 1
    assert stats["saturated_or_nonfinite"] == 1


def test_centroid_uncertainty_decreases_with_snr():
    s1 = estimate_centroid_sigma_arcsec(3.5, 10.0, 1.012, floor_arcsec=0.1)
    s2 = estimate_centroid_sigma_arcsec(3.5, 100.0, 1.012, floor_arcsec=0.1)
    assert s2 < s1
    assert s2 > 0.1  # systematic floor dominates at high SNR
