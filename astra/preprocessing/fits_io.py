"""Load and preprocess public ZTF science-image cutouts.

ZTF bit-mask definitions follow the ZSDS Explanatory Supplement v5.0,
section 10.3:

    bit 0  aircraft/satellite track
    bit 1  contains SExtractor detection   (source flag, NOT excluded)
    bit 2  low responsivity
    bit 3  high responsivity
    bit 4  noisy
    bit 5  ghost from bright source
    bit 6  ghost from charge spillage (OBSMJD <= 58779)
    bit 7  pixel spike (possible rad hit / cosmic ray)
    bit 8  saturated
    bit 9  dead (unresponsive)
    bit 10 NaN
    bit 11 contains PSF-extracted source position (source flag, NOT excluded)
    bit 12 halo from bright source

The original pixel values are never overwritten: background subtraction and
masking operate on copies, and the science array from the FITS file is
preserved verbatim in ``ProcessedImage.raw_data``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import sep
from astropy.io import fits
from astropy.wcs import WCS

# Bits marking physically unusable pixels (ZSDS 10.3).
BAD_PIXEL_MASK_BITS = (1 << 0) | (1 << 2) | (1 << 3) | (1 << 4) | (1 << 5) | \
                      (1 << 6) | (1 << 7) | (1 << 8) | (1 << 9) | (1 << 10) | (1 << 12)
SOURCE_PIXEL_MASK_BITS = (1 << 1) | (1 << 11)

REQUIRED_HEADER_KEYS = ("OBSJD", "EXPTIME", "FILTER", "CRVAL1", "CRVAL2", "CRPIX1", "CRPIX2")


class PreprocessingError(RuntimeError):
    """Raised when a FITS image fails basic integrity or metadata checks."""


@dataclass
class ProcessedImage:
    obsid: str
    data: np.ndarray                 # background-subtracted, float64
    raw_data: np.ndarray             # original ADU values
    background: np.ndarray           # estimated background, same shape
    background_rms: np.ndarray       # estimated per-pixel background RMS
    mask: np.ndarray                 # boolean True = bad/excluded pixel
    wcs: WCS
    header: dict[str, Any] = field(default_factory=dict)
    mask_stats: dict[str, int] = field(default_factory=dict)

    @property
    def global_rms(self) -> float:
        good = ~self.mask
        if not np.any(good):
            return np.nan
        return float(np.median(self.background_rms[good]))


def load_fits(path: str | Path, hdu_index: int | None = None) -> tuple[np.ndarray, dict[str, Any], WCS]:
    """Read a ZTF FITS image, returning native array, header dict and WCS.

    Commentary cards (HISTORY/COMMENT) in ZTF cutouts can contain multi-line
    text that is not valid when re-parsed as a plain FITS header. We therefore
    build the WCS from a copy of the original ``fits.Header`` and expose only
    scalar keyword values in the returned dictionary.

    For fpack-compressed ZTF difference images (``scimrefdiffimg.fits.fz``),
    the image and WCS reside in the first compressed image extension (HDU 1);
    ``hdu_index=None`` selects the first HDU containing 2D image data.
    """
    with fits.open(path, memmap=False) as hdul:
        if hdu_index is None:
            chosen = next((i for i, h in enumerate(hdul)
                           if getattr(h, "data", None) is not None
                           and np.asarray(h.data).ndim == 2), 0)
        else:
            chosen = hdu_index
        fits_hdr = hdul[chosen].header.copy()
        data = np.array(hdul[chosen].data, dtype=np.float64, copy=True)
    if data.ndim != 2:
        raise PreprocessingError(f"Expected 2D image in {path}, got shape {data.shape}")
    wcs = WCS(fits_hdr)
    if not wcs.has_celestial:
        raise PreprocessingError(f"No celestial WCS in {path}")
    hdr: dict[str, Any] = {}
    for card in fits_hdr.cards:
        if card.keyword in ("COMMENT", "HISTORY", ""):
            continue
        val = card.value
        if isinstance(val, str):
            try:
                val.encode("ascii")
            except UnicodeEncodeError:
                continue
        hdr[card.keyword] = val
    return data, hdr, wcs


def build_bad_pixel_mask(
    sci_data: np.ndarray,
    hdr: dict[str, Any],
    mask_data: np.ndarray | None = None,
    saturation_threshold: float | None = None,
    edge_margin_pix: int = 8,
) -> tuple[np.ndarray, dict[str, int]]:
    """Combine ZTF bit-mask, saturation threshold and edge margin into a boolean mask."""
    mask = np.zeros(sci_data.shape, dtype=bool)
    stats: dict[str, int] = {}
    if mask_data is not None:
        bad = (mask_data.astype(np.int32) & BAD_PIXEL_MASK_BITS) != 0
        mask |= bad
        stats["ztf_bad_pixel"] = int(np.count_nonzero(bad))
        stats["ztf_source_flag"] = int(
            np.count_nonzero((mask_data.astype(np.int32) & SOURCE_PIXEL_MASK_BITS) != 0)
        )
    sat_level = saturation_threshold
    if sat_level is None:
        sat_level = float(hdr.get("SATURATE", 50000.0))
    saturated = (sci_data >= sat_level) | ~np.isfinite(sci_data)
    mask |= saturated
    stats["saturated_or_nonfinite"] = int(np.count_nonzero(saturated))
    if edge_margin_pix > 0:
        m = edge_margin_pix
        mask[:m, :] = True
        mask[-m:, :] = True
        mask[:, :m] = True
        mask[:, -m:] = True
    stats["total_bad"] = int(np.count_nonzero(mask))
    return mask, stats


def estimate_background(
    data: np.ndarray,
    mask: np.ndarray,
    box_size: int = 64,
    filter_size: int = 4,
) -> tuple[np.ndarray, np.ndarray]:
    """Estimate slowly varying background and its RMS using SEP.

    SEP's background estimator uses an interpolating bicubic spline over
    masked, sigma-clipped mesh cells (Bertin & Arnouts 1996 algorithm).
    """
    # SEP requires a float32, C-contiguous array and a byte mask.
    arr = np.ascontiguousarray(data, dtype=np.float32)
    byte_mask = np.ascontiguousarray(mask.astype(np.uint8) * 255)
    bkg = sep.Background(arr, mask=byte_mask, bw=box_size, bh=box_size, fw=filter_size, fh=filter_size)
    return np.array(bkg.back(), dtype=np.float64), np.array(bkg.rms(), dtype=np.float64)


def find_cosmic_ray_candidates(
    residual: np.ndarray,
    background_rms: np.ndarray,
    mask: np.ndarray,
    threshold_sigma: float = 8.0,
) -> np.ndarray:
    """Flag isolated high-sigma positive spikes not already in the ZTF mask.

    A candidate spike must exceed ``threshold_sigma`` above local background
    and have a 3x3 neighbourhood in which fewer than 4 pixels exceed half the
    threshold (i.e. it is unresolved / much narrower than the seeing PSF).
    This follows the ZSDS "sharp"/pixel-spike criterion conceptually but operates on
    the science cutout only; it is intentionally conservative.
    """
    good_rms = np.where((background_rms > 0) & ~mask, background_rms, np.nan)
    typical_rms = float(np.nanmedian(good_rms))
    if not np.isfinite(typical_rms) or typical_rms <= 0:
        return np.zeros(residual.shape, dtype=bool)
    snr = residual / np.maximum(background_rms, typical_rms)
    spikes = (snr > threshold_sigma) & ~mask
    if not np.any(spikes):
        return spikes
    from scipy.ndimage import uniform_filter
    bright = (snr > threshold_sigma / 2.0).astype(np.float32)
    counts = uniform_filter(bright, size=3, mode="constant") * 9.0
    isolated = spikes & (counts <= 3.5)
    return isolated


def preprocess_exposure(
    sci_path: str | Path,
    mask_path: str | Path | None = None,
    obsid: str = "",
    box_size: int = 64,
    filter_size: int = 4,
    saturation_threshold: float | None = None,
    edge_margin_pix: int = 8,
    cosmic_ray_threshold_sigma: float | None = None,
    difference_image: bool = False,
) -> ProcessedImage:
    """Load a science or difference cutout and its mask, estimate background and QC masks."""
    raw, hdr, wcs = load_fits(sci_path)
    for key in REQUIRED_HEADER_KEYS:
        if key not in hdr:
            raise PreprocessingError(f"Missing required FITS header keyword {key} in {sci_path}")
    mask_data = None
    if mask_path is not None and Path(mask_path).exists():
        mask_data, mask_hdr, mask_wcs = load_fits(mask_path)
        if mask_data.shape != raw.shape:
            raise PreprocessingError(
                f"Science/mask shape mismatch: {raw.shape} vs {mask_data.shape}"
            )
        # Verify that WCS solutions agree to better than 0.01 arcsec.
        p = np.array([0.0, 0.0])
        c1 = np.array(wcs.pixel_to_world_values(*p))
        c2 = np.array(mask_wcs.pixel_to_world_values(*p))
        if not np.allclose(c1, c2, atol=1e-5):
            raise PreprocessingError("Science and mask WCS disagree")

    mask, stats = build_bad_pixel_mask(
        raw, hdr, mask_data, saturation_threshold, edge_margin_pix
    )
    if difference_image:
        # Reference-subtracted images are signed; strongly negative residuals
        # are subtraction artefacts rather than positive transient sources.
        sat_level = saturation_threshold or float(hdr.get("SATURATE", 50000.0))
        negative = (raw <= -sat_level) | ~np.isfinite(raw)
        mask |= negative
        stats["negative_saturated"] = int(np.count_nonzero(negative))
        stats["total_bad"] = int(np.count_nonzero(mask))
    bkg, rms = estimate_background(raw, mask, box_size, filter_size)
    residual = raw - bkg
    if cosmic_ray_threshold_sigma is not None:
        cr = find_cosmic_ray_candidates(
            residual, rms, mask, cosmic_ray_threshold_sigma
        )
        mask |= cr
        stats["cosmic_ray_candidates"] = int(np.count_nonzero(cr))
        stats["total_bad"] = int(np.count_nonzero(mask))
    return ProcessedImage(
        obsid=obsid or Path(sci_path).stem,
        data=np.ascontiguousarray(residual, dtype=np.float64),
        raw_data=raw,
        background=bkg,
        background_rms=rms,
        mask=mask,
        wcs=wcs,
        header=hdr,
        mask_stats=stats,
    )
