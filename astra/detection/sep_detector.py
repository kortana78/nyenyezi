"""Source extraction and astrometry with SEP (Bertin & Arnouts 1996).

Astrometric uncertainty model
-----------------------------
For a Gaussian PSF of width sigma = FWHM / 2.355, the centroid uncertainty
from pixel noise is approximately::

    sigma_centroid_pix = FWHM / (2.355 * SNR)

(Bohlin et al. 2014; ZTF astrometric precision is ~10-30 mas for bright
sources). We add a systematic astrometric floor in quadrature, representing
the ZTF SCAMP astrometric solution residuals (ZSDS Explanatory Supplement,
section 10.4: in-grid median astrometric residual < 0.7 arcsec, typically
~0.05-0.15 arcsec). The reported ``astrometric_sigma_arcsec`` is therefore a
conservative per-detection uncertainty used by the tracklet association and
cross-identification stages.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

import numpy as np
import sep
from astropy.wcs import WCS

from astra.preprocessing.fits_io import ProcessedImage

FWHM_TO_SIGMA = 2.0 * np.sqrt(2.0 * np.log(2.0))


@dataclass
class Detection:
    obsid: str
    mid_exposure_mjd: float
    x: float                     # 0-based image pixel coordinate
    y: float
    ra: float                    # ICRS degrees
    dec: float
    snr: float
    flux: float
    flux_err: float
    fwhm_pix: float
    semi_major_pix: float
    semi_minor_pix: float
    position_angle_deg: float
    area_pix: float
    local_background: float
    local_background_rms: float
    mag: float | None = None
    mag_err: float | None = None
    astrometric_sigma_arcsec: float = np.nan
    sep_flags: int = 0
    qc_flags: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["qc_flags"] = list(self.qc_flags)
        return d


def pixel_scale_arcsec(wcs: WCS, x: float, y: float) -> float:
    """Local pixel scale in arcsec/pixel from the WCS CD matrix at (x, y)."""
    cd = wcs.pixel_scale_matrix
    det = abs(float(np.linalg.det(cd)))
    if det == 0 or not np.isfinite(det):
        return np.nan
    return np.sqrt(det) * 3600.0


def estimate_centroid_sigma_arcsec(
    fwhm_pix: float, snr: float, scale_arcsec_per_pix: float, floor_arcsec: float = 0.10
) -> float:
    """Combine statistical centroid uncertainty with an astrometric floor."""
    if snr <= 0 or fwhm_pix <= 0 or not np.isfinite(scale_arcsec_per_pix):
        return np.nan
    stat = (fwhm_pix / FWHM_TO_SIGMA) / snr * scale_arcsec_per_pix
    return float(np.hypot(stat, floor_arcsec))


def extract_sources(
    image: ProcessedImage,
    mid_exposure_mjd: float,
    detection_threshold_sigma: float = 2.5,
    analysis_threshold_sigma: float = 1.5,
    min_area_pix: int = 2,
    deblend_nthresh: int = 32,
    deblend_cont: float = 0.005,
    min_fwhm_pix: float = 0.5,
    max_fwhm_pix: float = 12.0,
    astrometric_floor_arcsec: float = 0.10,
) -> list[Detection]:
    """Detect sources with SEP and measure astrometry/photometry.

    A WCS solution is evaluated at every detection; SEP's ``x``/``y`` are
    0-based and match ``astropy.wcs.WCS.pixel_to_world_values`` conventions.
    """
    data = np.ascontiguousarray(image.data, dtype=np.float32)
    err = np.ascontiguousarray(image.background_rms, dtype=np.float32)
    mask = np.ascontiguousarray(image.mask.astype(np.uint8) * 255)
    zp = image.header.get("MAGZP")
    zp = float(zp) if zp not in (None, "", 0.0) else None
    gain = image.header.get("GAIN")
    gain = float(gain) if gain not in (None, "", 0.0) else None

    try:
        objects = sep.extract(
            data,
            thresh=detection_threshold_sigma,
            err=err,
            gain=gain,
            mask=mask,
            minarea=min_area_pix,
            deblend_nthresh=deblend_nthresh,
            deblend_cont=deblend_cont,
            clean=True,
            clean_param=analysis_threshold_sigma,
        )
    except Exception as exc:  # pragma: no cover - SEP propagates C-level errors
        raise RuntimeError(f"SEP extraction failed for {image.obsid}: {exc}") from exc

    detections: list[Detection] = []
    h, w = data.shape
    for obj in objects:
        qc: list[str] = []
        flags = int(obj["flag"])
        if flags & 0x01:
            qc.append("aperture_incomplete")
        if flags & 0x02:
            qc.append("aperture_padded")
        if flags & 0x04:
            qc.append("blended")
        if flags & 0x08:
            qc.append("near_boundary")
        if flags & 0x10:
            qc.append("negative_image_pixels")
        if not np.isfinite(obj["x"]) or not np.isfinite(obj["y"]):
            continue
        x, y = float(obj["x"]), float(obj["y"])
        if not (0 <= x < w and 0 <= y < h):
            qc.append("outside_cutout")
            continue
        # SEP's a,b are second-moment semi-axes; for a Gaussian, FWHM = 2.355*sigma
        # and sigma ~ sqrt((a^2+b^2)/2) is a robust isotropic width estimate.
        fwhm = FWHM_TO_SIGMA * float(np.sqrt(0.5 * (obj["a"] ** 2 + obj["b"] ** 2)))
        local_rms = float(image.background_rms[int(round(y)), int(round(x))])
        if not np.isfinite(local_rms) or local_rms <= 0:
            local_rms = float(image.global_rms)
        flux, area = float(obj["flux"]), float(obj["npix"])
        # Poisson (photoelectron) + background noise; gain is e-/ADU.
        poisson = max(flux, 0.0) / gain if gain is not None else 0.0
        flux_err = float(np.sqrt(poisson + area * local_rms ** 2))
        snr = flux / flux_err if flux_err > 0 else np.nan
        if not np.isfinite(snr):
            continue
        scale = pixel_scale_arcsec(image.wcs, x, y)
        sigma_arcsec = estimate_centroid_sigma_arcsec(fwhm, snr, scale, astrometric_floor_arcsec)
        if fwhm < min_fwhm_pix:
            qc.append("sub_psf_fwhm_cosmic_ray_suspect")
        if fwhm > max_fwhm_pix:
            qc.append("extended_or_streak")
        if snr > 2000:
            qc.append("very_bright_saturated_suspect")
        ra, dec = image.wcs.pixel_to_world_values(x, y)
        mag = -2.5 * np.log10(flux) + zp if (zp is not None and flux > 0) else None
        mag_err = (2.5 / np.log(10.0)) * (flux_err / flux) if (mag is not None and flux > 0) else None
        detections.append(
            Detection(
                obsid=image.obsid,
                mid_exposure_mjd=mid_exposure_mjd,
                x=x, y=y, ra=float(ra), dec=float(dec),
                snr=snr, flux=flux, flux_err=flux_err,
                fwhm_pix=fwhm,
                semi_major_pix=float(obj["a"]),
                semi_minor_pix=float(obj["b"]),
                position_angle_deg=float(np.degrees(obj["theta"])),
                area_pix=float(obj["npix"]),
                local_background=float(image.background[int(round(y)), int(round(x))]),
                local_background_rms=local_rms,
                mag=mag, mag_err=mag_err,
                astrometric_sigma_arcsec=sigma_arcsec,
                sep_flags=flags,
                qc_flags=tuple(qc),
            )
        )
    return detections
