#!/usr/bin/env python
"""Forward-model photometry: load frames, fit galaxy+SN, write results.

Reads a run config, extracts stamps, builds pixelized PRFs, and
iteratively fits a spline galaxy plus per-epoch point-source
amplitudes. ``run_phot`` is the pipeline entry point.
"""
import fmphot.common.threads as _fmphot_threads
_fmphot_threads.pin_thread_env()
from numpy import *
from numpy.fft import rfft2, irfft2
from builtins import max, min
from astropy.io import fits
import multiprocessing
import sys
import os
from collections import OrderedDict
from scipy.interpolate import interp2d, SmoothBivariateSpline
from scipy.stats import scoreatpercentile
from astropy import wcs
from scipy import fftpack as ft
from fmphot import __version__
from fmphot.analysis.photometry.optimizer import (
    save_img, miniLM_new, miniLM_accumulated, miniNM_new)
from fmphot.analysis.photometry.interpolate import (
    map_quadratic, spline_prefilter, spline_sample_coords)
import gzip
import pickle as pickle
import time
import json

import warnings
warnings.filterwarnings('ignore')

# version history:
# 1.0 05-01-2018: First release
# 1.01 05-01-2018: Update to handle patches off the edge.
# 1.02 05-02-2018: added SN_centroid_prior_arcsec setting
# 1.03 05-05-2018: added fitSNoffset
# 1.04 05-24-2018: won't crash if an image has no good pixels
# 1.05 05-25-2018: Checks for NaN's in science data (not just error)
# 1.06 05-27-2018: Added apodize setting
# 1.07 06-01-2018: interp2d has a bug. Switched to SmoothBivariateSpline
# 1.08 06-03-2018: Added summary of large pulls, possibly an indicator for bad pixels. Fixed DoF bug.
# 1.09 06-04-2018: RA0, Dec0 can now be image-dependent (for when images are not aligned)
# 1.10 07-12-2018: Better derivative scales on flux
# 1.11 07-13-2018: Fixed map_coords! prefilter = True now
# 1.12 07-13-2018: Fixed map_coords for the galaxy! prefilter = True now
# 1.13 07-16-2018: Identifies SN flux in iteration
# 1.2 07-16-2018: Checks for convergence
# 1.21 07-18-2018: Added option for iterative centroiding, useful for very large numbers of dithers
# 1.3 12-14-2018: Takes one PSF for each image now.
# 1.31 12-23-2018: Doesn't use sparse Jacobian for galaxy-only fit
# 1.32 1-21-2019: Saves model of just point source
# 1.32 01-02-2019: Fixed epochs bug when starting with non-zero epoch
# 1.33 01-16-2021: Dumps json of parsed to result file
# 1.34 07-24-2022: Refactored for running inside of pipeline and streamlined code
# 1.35 08-15-2026: Parallel load/centroid, subset galaxy fit, skip reload
# 1.36 08-15-2026: Numba quadratic interpolator + parallel Jacobian columns
# 1.37 08-15-2026: Reuse galaxy JtJ, LRU coord cache, freeze sky in J,
#                  rFFT convolution, frame-parallel SN Jacobian, 5-smooth pad

# Fit-pool handle. Workers forked in start_worker_pool() must see this name;
# a missing global was the AT2017gfo Jacobian NameError (`pool is None`).
pool = None
_galaxy_j_cache = {}

def read_paramfile(parfl):
    """Read YAML ``fmphot.yaml`` or a legacy ``paramfile.txt``.

    Parameters
    ----------
    parfl : str
        Path to the run-config file.

    Returns
    -------
    settings : dict
        Parsed photometry settings.
    """
    from fmphot.common.config import settings_from_file
    return settings_from_file(parfl)


def finish_settings(settings):
    """Finalize and check settings.

    Parameters
    ----------
    settings : dict
        Raw settings from ``read_paramfile``. Updated in place
        with ``n_img``, integer ``epochs``, ``n_coeff``, and
        per-image lists.

    Returns
    -------
    settings : dict
        The same dictionary after validation.
    """

    assert settings["patch"] % 2 == 1, "patch must be odd!"
    settings["n_img"] = len(settings["images"])

    settings["fitSNoffset"] # Making sure it's there

    settings["epoch_names"] = [0]

    epoch_numbers = []
    for ep in settings["epochs"]:
        if settings["epoch_names"].count(ep) == 0:
            settings["epoch_names"].append(ep)
        epoch_numbers.append(settings["epoch_names"].index(ep))
    settings["epochs"] = array(epoch_numbers)



    settings["n_epoch"] = max(settings["epochs"])
    settings["oversample2"] = int(floor(settings["oversample"]/2.))
    settings["n_coeff"] = reshape_coeffs(coeffs = zeros(100000), radius = settings["splineradius"], return_coeffs_not_size = 0)

    for img in settings["images"]:
        assert img.count("_pam_") == 0
        assert img.count("_pam.") == 0

    assert settings["renormpsf"] == 0

    try:
        settings["iterative_centroid"]
    except:
        settings["iterative_centroid"] = 0

    if settings["iterative_centroid"] and settings["fitSNoffset"]:
        assert 0, "Can't iterate a SN centroid. All images must be fit!"
    if settings.get("freeze_galaxy_on_templates", 1):
        settings["fitSNoffset"] = 0

    for key in ["sciext", "errext", "dqext", "errscale", "pixel_area_map", "bad_pixel_list", "RA0", "Dec0", "psfs"]:
        if type(settings[key]) != list:
            settings[key] = [settings[key]]*settings["n_img"]

    if len(settings["psfs"]) == 1:
        settings["psfs"] = [settings["psfs"][0] for i in range(settings["n_img"])]

    for key in ["RA0", "Dec0"]:
        settings[key] = array(settings[key])

    for key in ["sciext", "errext", "dqext", "errscale", "pixel_area_map", "bad_pixel_list", "images", "epochs", "psfs"]:
        assert len(settings[key]) == settings["n_img"], key + " has wrong length!"

    try:
        settings["galaxy_fit_nmax"]
    except:
        settings["galaxy_fit_nmax"] = 0

    try:
        settings["freeze_galaxy_on_templates"]
    except:
        settings["freeze_galaxy_on_templates"] = 1

    settings.setdefault("fit_host_prfs", 0)
    settings.setdefault("max_host_prfs", 15)
    settings.setdefault("extra_sources", [])
    if settings.get("extra_ampl") is None:
        settings["extra_ampl"] = zeros(0, dtype=float64)

    print("n_img {0} n_epoch {1} n_coeff {2} patch {3} "
        "splineradius {4} splinepixelscale {5} galaxy_fit_nmax {6} "
        "freeze_galaxy {7}".format(
        settings["n_img"], settings["n_epoch"], settings["n_coeff"],
        settings["patch"], settings["splineradius"],
        settings["splinepixelscale"], settings["galaxy_fit_nmax"],
        settings["freeze_galaxy_on_templates"]))
    return settings

JACOBIAN_MAX_GB = 36.0


def _estimate_jacobian_gb(n_resid, n_par):
    """Estimate dense-Jacobian memory in gigabytes.

    Parameters
    ----------
    n_resid : int
        Number of residual rows.
    n_par : int
        Number of free parameters (columns).

    Returns
    -------
    gb : float
        ``n_resid * n_par * 8`` bytes, in GB.
    """
    return float(n_resid) * float(n_par) * 8.0 / 1e9


def _pick_strided(idx, n):
    """Choose up to ``n`` evenly spaced indices from ``idx``.

    Parameters
    ----------
    idx : sequence of int
        Candidate image indices.
    n : int
        Maximum number to keep.

    Returns
    -------
    chosen : list of int
        Stride-sampled indices, padded from leftovers if needed.
    """
    if n <= 0 or not idx:
        return []
    if n >= len(idx):
        return list(idx)
    step = max(1, int(round(len(idx) / float(n))))
    chosen = list(idx[::step][:n])
    if len(chosen) < n:
        extras = [i for i in idx if i not in chosen]
        chosen.extend(extras[:n - len(chosen)])
    return chosen


def choose_galaxy_fit_indices(settings, templates_only=None):
    """Image indices for the galaxy spline fit.

    Default is every template frame so SN light cannot leak into the
    spline. ``galaxy_fit_nmax`` > 0 still stride-samples if a cap is
    requested. Memory is handled by :func:`galaxy_fit_batches`, not
    by dropping frames.

    Parameters
    ----------
    settings : dict
        Fit settings with ``epochs``, ``galaxy_fit_nmax``, and
        ``freeze_galaxy_on_templates``.
    templates_only : bool or None, optional
        If True, use only epoch-0 frames. ``None`` reads
        ``freeze_galaxy_on_templates`` (default True).

    Returns
    -------
    chosen : list of int
        Sorted image indices for the galaxy fit.
    """
    epochs = array(settings["epochs"])
    templ = list(where(epochs == 0)[0])
    sci = list(where(epochs > 0)[0])
    if templates_only is None:
        templates_only = bool(settings.get("freeze_galaxy_on_templates", 1))
    nmax = int(settings.get("galaxy_fit_nmax", 0) or 0)

    if templates_only and templ:
        pool_inds = templ
    else:
        pool_inds = templ + sci
    if nmax > 0:
        chosen = _pick_strided(pool_inds, nmax)
    else:
        chosen = list(pool_inds)
    print("Galaxy fit on {0} frames (of {1} eligible)".format(
        len(chosen), len(pool_inds)))
    return sorted(chosen)


def galaxy_fit_batches(indices, settings, max_gb=None):
    """Split galaxy-fit frames so each dense Jacobian stays under ``max_gb``.

    Parameters
    ----------
    indices : sequence of int
        Image indices to include.
    settings : dict
        Uses ``patch``, ``n_coeff``, and ``n_img``.
    max_gb : float or None, optional
        Dense-Jacobian memory cap in GB. Default is
        ``JACOBIAN_MAX_GB``.

    Returns
    -------
    batches : list of list of int
        Contiguous index groups. Every input index appears once.
    """
    if max_gb is None:
        max_gb = JACOBIAN_MAX_GB
    indices = list(indices)
    if not indices:
        return []
    n_par = int(settings["n_coeff"])
    patch2 = int(settings["patch"]) ** 2
    n_prior = 2 * int(settings.get("n_img", len(indices)))
    n_per = len(indices)
    while n_per > 1 and _estimate_jacobian_gb(
            n_per * patch2 + n_prior, n_par) > float(max_gb):
        n_per -= 1
    return [indices[i:i + n_per] for i in range(0, len(indices), n_per)]


def science_indices(settings):
    """Return indices of frames with epoch greater than 0.

    Parameters
    ----------
    settings : dict
        Fit settings containing integer ``epochs``.

    Returns
    -------
    inds : list of int
        Science-image indices.
    """
    epochs = array(settings["epochs"])
    return list(where(epochs > 0)[0])


MJY_SR_PER_ARCSEC2_TO_UJY = 23.5045
IRAC_NATIVE_ARCSEC = 1.2


def sn_ampl_to_ujy(ampl, psf_sum, pixscale_arcsec=IRAC_NATIVE_ARCSEC):
    """Convert SN_ampl * sum(pixelized PRF) from MJy/sr to µJy.

    Parameters
    ----------
    ampl : float
        Fitted SN amplitude in MJy/sr per PRF sum.
    psf_sum : float
        Sum of the pixelized PRF used for that epoch.
    pixscale_arcsec : float, optional
        Native pixel scale in arcseconds. Default is 1.2.

    Returns
    -------
    flux : float
        Point-source flux in microjanskys.
    """
    return float(ampl) * float(psf_sum) * MJY_SR_PER_ARCSEC2_TO_UJY * (
        float(pixscale_arcsec) ** 2)


def extract_sn_cmat(Cmat, settings):
    """SN-amplitude covariance. SN-only LM returns an n_epoch block.

    Parameters
    ----------
    Cmat : array-like or None
        Full or SN-only covariance from the last LM step.
    settings : dict
        Fit settings; uses ``n_epoch``.

    Returns
    -------
    SNCmat : ndarray
        ``(n_epoch, n_epoch)`` SN-amplitude covariance.

    Raises
    ------
    ValueError
        If ``Cmat`` is None, not square, or too small to parse.
    """
    n_epoch = int(settings["n_epoch"])
    if Cmat is None:
        raise ValueError('Cmat is None')
    Cmat = array(Cmat, dtype=float64)
    if Cmat.ndim != 2 or Cmat.shape[0] != Cmat.shape[1]:
        raise ValueError('Cmat is not square')
    if Cmat.shape == (n_epoch, n_epoch):
        return Cmat
    parsed = parseCmat(Cmat, settings)
    if parsed is None or size(parsed) < n_epoch ** 2:
        raise ValueError('SNCmat is empty or too small')
    return array(parsed, dtype=float64)

def _as_index(value):
    """Python int for slices/shapes. NumPy 2 rejects float64 in zeros().

    Parameters
    ----------
    value : float or int
        Index-like value to round.

    Returns
    -------
    index : int
        Nearest integer.
    """
    return int(around(value))


def robust_index(dat, i1, i2, j1, j2, fill_value = 0):
    """Slice ``dat[i1:i2, j1:j2]``, padding with ``fill_value`` off-edge.

    Parameters
    ----------
    dat : ndarray
        Two-dimensional image.
    i1, i2 : int or float
        Row slice bounds (half-open).
    j1, j2 : int or float
        Column slice bounds (half-open).
    fill_value : float, optional
        Value used in the padded border. Default is 0.

    Returns
    -------
    cutout : ndarray
        Patch of shape ``(i2 - i1, j2 - j1)``.
    """
    i1 = _as_index(i1)
    i2 = _as_index(i2)
    j1 = _as_index(j1)
    j2 = _as_index(j2)
    sh = dat.shape

    paddat = zeros([sh[0] + (i2 - i1)*2, sh[1] + (j2 - j1)*2], dtype=dat.dtype) + fill_value
    paddat[i2 - i1: i2 - i1 + sh[0], j2 - j1: j2 - j1 + sh[1]] = dat

    return paddat[i1 + (i2 - i1):i2 + (i2 - i1),
                  j1 + (j2 - j1):j2 + (j2 - j1)]


def apply_okay_dqs(dq, okaydqs):
    """Clear allowed DQ bits. NumPy 2 rejects ``~0`` as uint8 (-1).

    Parameters
    ----------
    dq : array-like
        Data-quality image.
    okaydqs : sequence of int
        Bit values that should not flag a pixel as bad.

    Returns
    -------
    dq : ndarray
        uint8 DQ with allowed bits cleared.
    """
    dq = array(dq, dtype=uint8, copy=True)
    for okaydq in okaydqs:
        dq = bitwise_and(dq, uint8(~uint8(int(okaydq) & 255)))
    return dq


def oversampled_pixel_grid(pix_xy, padsize, oversample, patch):
    """Native-pixel coordinates of the FFT-padded, oversampled model grid.

    Parameters
    ----------
    pix_xy : array-like
        ``(x, y)`` of the stamp center in FITS 1-indexed pixels.
    padsize : int
        FFT pad length in oversampled pixels.
    oversample : int
        PSF oversampling factor.
    patch : int
        Native stamp size in pixels.

    Returns
    -------
    subxs, subys : ndarray
        Meshgrids of native-pixel x and y on the padded grid.
    """
    subxs = arange(padsize, dtype=float64) / oversample
    subys = arange(padsize, dtype=float64) / oversample
    center = median(arange(patch * oversample, dtype=float64) / oversample)
    subxs = subxs - center + pix_xy[0]
    subys = subys - center + pix_xy[1]
    return meshgrid(subxs, subys)


def stamp_ij_from_sky(ra, dec, wcs_obj, pix_xy, patch):
    """Stamp (row, col) of a sky position; replaces SmoothBivariateSpline.

    Parameters
    ----------
    ra : float
        Right ascension in degrees.
    dec : float
        Declination in degrees.
    wcs_obj : astropy.wcs.WCS
        WCS of the parent image.
    pix_xy : array-like
        Stamp-center ``(x, y)`` in FITS pixels.
    patch : int
        Native stamp size.

    Returns
    -------
    i, j : float
        Row and column in the stamp (0-indexed, fractional).
    """
    x, y = wcs_obj.all_world2pix([[float(ra), float(dec)]], 1)[0]
    patch2 = (int(patch) - 1) / 2.0
    return y - pix_xy[1] + patch2, x - pix_xy[0] + patch2


def stamp_ij_to_sky(i_st, j_st, wcs_obj, pix_xy, patch):
    """Sky position of a stamp pixel; inverse of ``stamp_ij_from_sky``.

    Parameters
    ----------
    i_st, j_st : float
        Row and column in the stamp (0-indexed, fractional).
    wcs_obj : astropy.wcs.WCS
        WCS of the parent image.
    pix_xy : array-like
        Stamp-center ``(x, y)`` in FITS pixels.
    patch : int
        Native stamp size.

    Returns
    -------
    ra, dec : float
        Right ascension and declination in degrees.
    """
    patch2 = (int(patch) - 1) / 2.0
    y = float(i_st) + pix_xy[1] - patch2
    x = float(j_st) + pix_xy[0] - patch2
    ra, dec = wcs_obj.all_pix2world([[x, y]], 1)[0]
    return float(ra), float(dec)


def estimate_offstamp_sky(sci, pixelrange, min_pix=50):
    """Median sky from the same CBCD, excluding the SN/galaxy stamp.

    The stamp-fitted sky aliases NGC 4993 into the pedestal. IRAC's 5.2'
    FOV still has empty chip around the galaxy.

    Parameters
    ----------
    sci : array-like
        Full science image.
    pixelrange : sequence of int
        ``[i0, i1, j0, j1]`` stamp box to exclude.
    min_pix : int, optional
        Minimum finite off-stamp pixels required. Default is 50.

    Returns
    -------
    sky : float
        Median of remaining finite pixels, or 0.0 if too few.
    """
    work = array(sci, dtype=float64, copy=True)
    i0, i1, j0, j1 = [int(v) for v in pixelrange]
    i0c = max(i0, 0)
    i1c = min(i1, work.shape[0])
    j0c = max(j0, 0)
    j1c = min(j1, work.shape[1])
    if i1c > i0c and j1c > j0c:
        work[i0c:i1c, j0c:j1c] = nan
    good = isfinite(work)
    if int(good.sum()) < int(min_pix):
        return 0.0
    return float(median(work[good]))


def stamp_sky_from_faint_pixels(sci, model, invvar, faint_frac=0.3):
    """Residual pedestal from the faintest model pixels only.

    Parameters
    ----------
    sci : ndarray
        Science stamp.
    model : ndarray
        Current model stamp (galaxy + SN, no sky).
    invvar : ndarray
        Inverse-variance weights; zeros are ignored.
    faint_frac : float, optional
        Fraction of the faintest |model| pixels used.
        Default is 0.3.

    Returns
    -------
    sky : float
        Inverse-variance weighted residual mean, or 0.0.
    """
    good = invvar > 0
    if not good.any():
        return 0.0
    thresh = scoreatpercentile(abs(model[good]), 100.0 * float(faint_frac))
    faint = good & (abs(model) <= thresh)
    if not faint.any():
        faint = good
    return float(sum((sci - model)[faint] * invvar[faint]) / sum(invvar[faint]))


def read_image(im, pam, bad_pix_list, exts, settings, RA0, Dec0):
    """Reads patches from image files.

    Parameters
    ----------
    im : str
        Path to the merged science FITS (SCI/ERR/DQ extensions).
    pam : str
        Pixel-area-map path (currently unused; PAM is set to 1).
    bad_pix_list : str
        Bad-pixel list path (currently unused; lists stay empty).
    exts : sequence of int
        ``[sciext, errext, dqext]`` extension numbers.
    settings : dict
        Fit settings; uses ``patch`` and ``splinepixelscale``.
    RA0 : float
        Stamp-center RA in degrees.
    Dec0 : float
        Stamp-center Dec in degrees.

    Returns
    -------
    data : list of ndarray
        Science, error, and DQ stamps.
    pix_xy : ndarray
        Rounded stamp-center ``(x, y)`` in FITS pixels.
    w : astropy.wcs.WCS
        WCS of the science extension.
    pixel_area_map : ndarray
        PAM stamp (filled with 1.0).
    tmp_bad_pix : ndarray
        Integer bad-pixel stamp.
    mjd : float
        Mid-exposure MJD, or 0 if headers are missing.
    pixelrange : list of int
        ``[i0, i1, j0, j1]`` native-pixel box.
    """

    badx = [] ; bady = []

    patch2 = int(floor(settings["patch"]/2.))

    data = []
    f = fits.open(im)

    try:
        mjd = 0.5*(f[0].header["EXPSTART"] + f[0].header["EXPEND"])
    except:

        try:
            mjd = f[0].header["BMJD_OBS"]
        except:
            print("Couldn't read EXPSTART/EXPEND/BMJD_OBS!")
            mjd = 0.


    w = wcs.WCS(f[exts[0]].header)
    pix_xy = w.all_world2pix([[RA0, Dec0]], 1)[0]

    pix_xy = array(around(pix_xy), dtype=float64)

    corner_x = array([pix_xy[0] - settings["patch"], pix_xy[0] + settings["patch"]])
    corner_y = array([pix_xy[1] - settings["patch"], pix_xy[1] + settings["patch"]])
    _, corner_dec = w.wcs_pix2world(
        array([corner_x[0], corner_x[1], corner_x[0], corner_x[1]]),
        array([corner_y[0], corner_y[0], corner_y[1], corner_y[1]]), 1)
    assert corner_dec.max() - corner_dec.min() > settings["splinepixelscale"]*(2*settings["splineradius"] + 1)*1.05, "Spline overfills patch!"

    tmp_bad_pix = zeros(f[exts[0]].data.shape, dtype=int32)
    for k in range(len(badx)):
        tmp_bad_pix[bady[k] - 1, badx[k] - 1] = 1

    pixelrange = [_as_index(pix_xy[1] - patch2 - 1),
                  _as_index(pix_xy[1] + patch2),
                  _as_index(pix_xy[0] - patch2 - 1),
                  _as_index(pix_xy[0] + patch2)]
    frame_sky = estimate_offstamp_sky(f[exts[0]].data, pixelrange)

    tmp_bad_pix = robust_index(tmp_bad_pix,
                               pixelrange[0], pixelrange[1], pixelrange[2], pixelrange[3])

    for ext in exts:
        data.append(robust_index(array(f[ext].data, dtype=float64),
                                 pixelrange[0], pixelrange[1], pixelrange[2], pixelrange[3]))

    pixel_area_map = robust_index(array(f[ext].data, dtype=float64),
                                  pixelrange[0], pixelrange[1], pixelrange[2], pixelrange[3],
                                  fill_value = 1.)

    pixel_area_map[:,:]=1.0
    data[0] = data[0] - frame_sky

    f.close()

    return data, pix_xy, w, pixel_area_map, tmp_bad_pix, mjd, pixelrange


def _read_one_image(i):
    """Load one image using the module-level ``settings`` dict.

    Parameters
    ----------
    i : int
        Image index into ``settings["images"]``.

    Returns
    -------
    i : int
        The same index.
    result : tuple
        Return value of ``read_image``.
    """
    return i, read_image(im=settings["images"][i],
        pam=settings["pixel_area_map"][i],
        bad_pix_list=settings["bad_pixel_list"][i],
        exts=[settings[key][i] for key in ["sciext", "errext", "dqext"]],
        settings=settings, RA0=settings["RA0"][i], Dec0=settings["Dec0"][i])


def _circular_stamp_mask(n):
    """Inscribed-circle mask for an ``n x n`` photometry stamp.

    Matches the original apodize disk: ``r < n/2`` (i.e. ``patch2 + 0.5``).

    Parameters
    ----------
    n : int
        Stamp side length.

    Returns
    -------
    mask : ndarray of bool
        True inside the fitted disk.
    """
    n = int(n)
    center = 0.5 * (n - 1)
    yy, xx = ogrid[:n, :n]
    return (xx - center)**2 + (yy - center)**2 < (0.5 * n)**2


def _apply_circular_apodize(invvars, scidata, settings):
    """Zero stamp corners; optionally down-weight the disk edge.

    The galaxy spline is circular. Square-stamp corners are not
    modeled and must not enter the fit or the difference stack.

    Parameters
    ----------
    invvars : ndarray
        Inverse-variance stamp, modified copy returned.
    scidata : ndarray
        Science stamp, modified copy returned.
    settings : dict
        Uses ``apodize``. The circular mask is always applied.

    Returns
    -------
    invvars : ndarray
        Masked inverse variances.
    scidata : ndarray
        Science stamp with corners zeroed.
    """
    invvars = array(invvars, dtype=float64, copy=True)
    scidata = array(scidata, dtype=float64, copy=True)
    inside = _circular_stamp_mask(scidata.shape[0])
    invvars[~inside] = 0.
    scidata[~inside] = 0.
    if settings.get("apodize"):
        n = scidata.shape[0]
        center = 0.5 * (n - 1)
        rmax = 0.5 * n
        yy, xx = ogrid[:n, :n]
        radius = sqrt((xx - center)**2 + (yy - center)**2)
        apod = 1.0 - (radius / rmax)**8
        apod = where(inside, apod, 0.0)
        invvars *= apod**2
    return invvars, scidata


def _store_image_result(all_data, i, result):
    """Write one ``read_image`` result into ``all_data``.

    Parameters
    ----------
    all_data : dict
        Shared data store, updated in place.
    i : int
        Image index.
    result : tuple
        ``(data, pix_xy, wcs_obj, pixel_area_map, tmp_bad_pix, mjd,
        pixelrange)`` from ``read_image``.
    """
    (data, pix_xy, wcs_obj, pixel_area_map, tmp_bad_pix, mjd,
        pixelrange) = result

    all_data["wcs"][i] = wcs_obj
    all_data["pix_xy"][i] = pix_xy
    all_data["pixel_area_map"][i] = pixel_area_map
    all_data["mjd"][i] = mjd
    all_data["pixelranges"][i] = pixelrange

    DQ = apply_okay_dqs(data[2], settings["okaydqs"])
    DQ = array(DQ, dtype=int32) + tmp_bad_pix

    if "median_weighting" in settings.keys() and settings["median_weighting"]==1:
        invvars = (ones(data[1].shape)*median(data[1])*settings["errscale"][i])**-2. * (DQ == 0)
    else:
        invvars = (data[1]*settings["errscale"][i])**-2. * (DQ == 0)

    bad_inds = where(isinf(invvars) + isnan(invvars) + isnan(data[0]))
    invvars[bad_inds] = 0.
    data[0][bad_inds] = 0.
    invvars, data[0] = _apply_circular_apodize(invvars, data[0], settings)
    assert all(invvars >= 0)

    all_data["invvars"][i] = invvars
    all_data["scidata"][i] = data[0]


def get_data(settings, all_data, use_masked_dqs=False):
    """Read in the data.

    Parameters
    ----------
    settings : dict
        Fit settings with image paths and extension numbers.
    all_data : dict
        Data store to populate (WCS, stamps, invvars, MJDs).
    use_masked_dqs : bool, optional
        Accepted for API compatibility; unused in this loader.

    Returns
    -------
    all_data : dict
        The same dictionary after loading.
    """
    n_img = settings["n_img"]
    n_cpu = int(settings.get("n_cpu", 1) or 1)

    all_data["wcs"] = [None] * n_img
    all_data["pix_xy"] = [None] * n_img
    all_data["pixel_area_map"] = [None] * n_img
    all_data["mjd"] = [None] * n_img
    all_data["pixelranges"] = [None] * n_img
    all_data["invvars"] = [None] * n_img
    all_data["scidata"] = [None] * n_img

    print("Loading {0} images with {1} processes".format(n_img, n_cpu))
    chunksize = max(1, n_img // max(n_cpu * 4, 1))
    if n_cpu > 1:
        load_pool = multiprocessing.Pool(processes=n_cpu)
        try:
            results = load_pool.map(_read_one_image, range(n_img),
                                    chunksize=chunksize)
        finally:
            load_pool.close()
            load_pool.join()
    else:
        results = [_read_one_image(i) for i in range(n_img)]

    for i, result in results:
        _store_image_result(all_data, i, result)
        if (i + 1) % 100 == 0 or (i + 1) == n_img:
            print("  stored {0}/{1} images".format(i + 1, n_img))

    all_data["mjd"] = array(all_data["mjd"])
    return all_data


def _is_five_smooth(n):
    """True if ``n = 2^a * 3^b * 5^c``.

    Parameters
    ----------
    n : int
        Positive integer.

    Returns
    -------
    ok : bool
        Whether ``n`` is 5-smooth.
    """
    n = int(n)
    if n < 1:
        return False
    for p in (2, 3, 5):
        while n % p == 0:
            n //= p
    return n == 1


def fft_padsize(psf_shape, model_shape):
    """Smallest 5-smooth pad that holds a linear (non-wrapping) convolution.

    Must use the builtin max (not numpy.max). A circular FFT of the
    oversampled galaxy (635) with a 256-px PRF wraps the nucleus
    around the stamp and rings through AT2017gfo. Linear convolution
    needs ``psf + model - 1`` (891), then the next 5-smooth length.

    Parameters
    ----------
    psf_shape : sequence of int
        PSF array shape.
    model_shape : int
        Oversampled model length (``patch * oversample``).

    Returns
    -------
    padsize : int
        FFT length at least ``psf + model - 1``.
    """
    psf_n = max(int(s) for s in psf_shape)
    model_n = int(model_shape)
    needed = max(psf_n + model_n - 1, psf_n, model_n, 1)
    n = int(needed)
    while not _is_five_smooth(n):
        n += 1
    return n


def rfft_convolve(image, kernel_rfft):
    """Circular convolution of a real image with a stored rFFT kernel.

    Parameters
    ----------
    image : ndarray
        Real 2-D array.
    kernel_rfft : ndarray
        ``rfft2`` of the kernel, same spatial size as ``image``.

    Returns
    -------
    convolved : ndarray
        Real circular convolution, same shape as ``image``.
    """
    shape = image.shape
    return array(irfft2(rfft2(image) * kernel_rfft, s=shape).real,
                 dtype=float64)


def odd_extent(n):
    """Smallest odd length that can hold an n-pixel PSF.

    Parameters
    ----------
    n : int
        PSF side length.

    Returns
    -------
    extent : int
        ``n`` if odd, else ``n + 1``.
    """
    n = int(n)
    return n + (n % 2 == 0)


def _prepare_one_psf(args):
    """FFT-pad and recenter one PRF. Safe for a process pool.

    Parameters
    ----------
    args : tuple
        ``(psf, oversample, patch, psf_has_pix, verify)``.

    Returns
    -------
    psf : str
        PSF path (echoed for the caller).
    psfdata_fft : ndarray
        Recentered ``rfft2`` of the padded PRF.
    psfdata : ndarray
        Recentered odd-extent real-space PRF.
    filtered : ndarray
        Spline-prefiltered PRF for quadratic sampling.
    padsize : int
        FFT pad length.
    """
    psf, oversample, patch, psf_has_pix, verify = args
    f = fits.open(psf)
    psfdata = array(f[0].data, dtype=float64)
    f.close()
    assert sum(psfdata == psfdata.max()) == 1, "PSF has multiple pixels at the same maximum!"

    padsize = fft_padsize(psfdata.shape, patch * oversample)
    psfdata_pad = zeros([padsize]*2, dtype=float64)
    psfdata_pad[:psfdata.shape[0], :psfdata.shape[1]] = psfdata
    psfdata_odd = zeros([odd_extent(max(psfdata.shape))]*2, dtype=float64)
    assert len(psfdata_odd) % 2 == 1
    psfdata_odd[:psfdata.shape[0], :psfdata.shape[1]] = psfdata

    if not psf_has_pix:
        pixel = zeros([padsize]*2, dtype=float64)
        pixel[:oversample, :oversample] = 1.
        psfdata_pad = rfft_convolve(psfdata_pad, rfft2(pixel))
        pixel = zeros([len(psfdata_odd)]*2, dtype=float64)
        pixel[:oversample, :oversample] = 1.
        psfdata_odd = array(real(ft.ifft2(ft.fft2(psfdata_odd) * ft.fft2(pixel))), dtype=float64)

    maxinds = where(psfdata_pad == psfdata_pad.max())
    recenter = zeros([padsize]*2, dtype=float64)
    recenter[padsize - maxinds[0][0], padsize - maxinds[1][0]] = 1.
    psfdata_fft = rfft2(psfdata_pad) * rfft2(recenter)
    if verify:
        psf_test = array(irfft2(psfdata_fft, s=psfdata_pad.shape).real,
                        dtype=float64)
        assert abs(psf_test[0, 0] - psf_test.max()) < 1e-8

    maxinds = where(psfdata_odd == psfdata_odd.max())
    padsize_odd = len(psfdata_odd)
    recenter = zeros([padsize_odd]*2, dtype=float64)
    recenter[int(floor(psfdata.shape[0]/2.)) - maxinds[0][0],
             int(floor(psfdata.shape[1]/2.)) - maxinds[1][0]] = 1.
    psfdata = array(real(ft.ifft2(ft.fft2(psfdata_odd) * ft.fft2(recenter))),
                    dtype=float64)
    return psf, psfdata_fft, psfdata, spline_prefilter(psfdata), padsize


def get_PSFs(settings):
    """Read in the PSFs. Store FFTs. In the future, don't bother storing FFTs for point sources!!!

    Parameters
    ----------
    settings : dict
        Fit settings with ``psfs``, ``oversample``, ``patch``,
        ``psf_has_pix``, ``n_cpu``, and ``base_dir``.

    Returns
    -------
    all_data : dict
        Data store with ``psf_FFTs``, ``psf_subpixelized``, and
        ``psf_filtered``. Also sets ``settings["padsize"]``.
    """
    all_data = dict(scidata = [], invvars = [], RAs = [], Decs = [])

    all_data["psf_FFTs"] = {}
    all_data["psf_subpixelized"] = {}
    all_data["psf_filtered"] = {}
    all_data["_xy"] = OrderedDict()
    all_data["_radec"] = OrderedDict()

    basedir = settings["base_dir"]
    psfs = list(unique(settings["psfs"]))
    n_cpu = int(settings.get("n_cpu", 1) or 1)
    print("Preparing {0} PSFs with {1} processes".format(len(psfs), n_cpu))
    jobs = [(psf, settings["oversample"], settings["patch"],
             settings["psf_has_pix"], i == 0) for i, psf in enumerate(psfs)]
    if n_cpu > 1 and len(psfs) > 1:
        chunksize = max(1, len(psfs) // max(n_cpu * 4, 1))
        pool = multiprocessing.Pool(processes=n_cpu)
        try:
            prepared = pool.map(_prepare_one_psf, jobs, chunksize=chunksize)
        finally:
            pool.close()
            pool.join()
    else:
        prepared = [_prepare_one_psf(job) for job in jobs]

    for psf, psfdata_fft, psfdata, filtered, padsize in prepared:
        settings["padsize"] = padsize
        all_data["psf_FFTs"][psf] = psfdata_fft
        all_data["psf_subpixelized"][psf] = psfdata
        all_data["psf_filtered"][psf] = filtered

    if prepared:
        save_img(prepared[0][2], os.path.join(basedir, "psf_subpixelized.fits"))
        print("psf shape ", prepared[0][2].shape, "padsize", settings["padsize"])
    return all_data

##########################################

def reshape_coeffs(coeffs, radius, return_coeffs_not_size = 1):
    """Pack 1-D circular-spline coefficients onto a 2-D grid.

    Parameters
    ----------
    coeffs : array-like
        Flattened coefficients inside the spline radius.
    radius : int
        Spline radius in nodes.
    return_coeffs_not_size : int, optional
        If truthy, return the 2-D grid; otherwise return the
        number of nodes. Default is 1.

    Returns
    -------
    reshaped : ndarray or int
        ``(2*radius+1, 2*radius+1)`` grid, or the node count.
    """
    reshaped = zeros([2*radius + 1, 2*radius + 1], dtype=float64)


    ind = 0
    for i in range(2*radius + 1):
        for j in range(2*radius + 1):
           if (i - radius)**2. + (j - radius)**2. < radius**2.:
               reshaped[i,j] = coeffs[ind]
               ind += 1

    if return_coeffs_not_size:
        return reshaped
    else:
        return ind

def unreshape_coeffs(coeffs, radius):
    """Flatten a circular 2-D spline grid back to 1-D.

    Parameters
    ----------
    coeffs : ndarray
        ``(2*radius+1, 2*radius+1)`` coefficient grid.
    radius : int
        Spline radius in nodes.

    Returns
    -------
    OneD_coeffs : ndarray
        Coefficients inside the circular mask, row-major.
    """
    OneD_coeffs = []

    for i in range(2*radius + 1):
        for j in range(2*radius + 1):
           if (i - radius)**2. + (j - radius)**2. < radius**2.:
               OneD_coeffs.append(coeffs[i,j])
    return array(OneD_coeffs)


def parseCmat(Cmat, settings):
    """Extract the SN-amplitude block from a full parameter covariance.

    Parameters
    ----------
    Cmat : ndarray
        Square covariance of the packed parameter vector.
    settings : dict
        Fit settings used to skip galaxy, dither, and offset
        blocks.

    Returns
    -------
    SNCmat : ndarray
        ``(n_epoch, n_epoch)`` SN-amplitude covariance.
    """

    ind = 0
    ind += settings["n_coeff"]
    ind += settings["n_img"]
    ind += settings["n_img"]
    if settings["fitSNoffset"]:
        ind += 1
        ind += 1

    SNCmat = Cmat[ind:ind+settings["n_epoch"], ind:ind+settings["n_epoch"]]
    ind += settings["n_epoch"]

    return SNCmat


def parseP(P, settings):
    """P is a vector of parameters.

    Parameters
    ----------
    P : array-like
        Packed parameter vector: spline coeffs, dRA, dDec,
        SN offsets, then SN amplitudes.
    settings : dict
        Fit settings with ``n_coeff``, ``n_img``, ``n_epoch``,
        ``splineradius``, ``RA0``, and ``Dec0``.

    Returns
    -------
    parsed : dict
        Named parameter arrays, including ``pt_RA`` / ``pt_Dec``.
    """

    parsed = {}

    ind = 0
    parsed["coeffs"] = reshape_coeffs(P[ind:ind+settings["n_coeff"]],
        settings["splineradius"])
    ind += settings["n_coeff"]

    parsed["dRA"] = P[ind:ind+settings["n_img"]]
    ind += settings["n_img"]
    parsed["dDec"] = P[ind:ind+settings["n_img"]]
    ind += settings["n_img"]

    parsed["sndRA_offset"] = P[ind]
    ind += 1
    parsed["sndDec_offset"] = P[ind]
    ind += 1

    parsed["SN_ampl"] = P[ind:ind+settings["n_epoch"]]
    ind += settings["n_epoch"]

    parsed["pt_RA"] = settings["RA0"]+parsed["dRA"]+parsed["sndRA_offset"]
    parsed["pt_Dec"] = settings["Dec0"]+parsed["dDec"]+parsed["sndDec_offset"]

    return parsed


def unparseP(parsed, settings):
    """parsed is a dictionary of parameters.

    Parameters
    ----------
    parsed : dict
        Named parameters from ``parseP``.
    settings : dict
        Fit settings; uses ``splineradius``.

    Returns
    -------
    P : ndarray
        Packed 1-D parameter vector.
    """

    P = concatenate((unreshape_coeffs(parsed["coeffs"],
        settings["splineradius"]), parsed["dRA"], parsed["dDec"],
        [parsed["sndRA_offset"]], [parsed["sndDec_offset"]], parsed["SN_ampl"]
    ))
    return P

##########################################

def _in_worker():
    """Return True if this process is a multiprocessing worker.

    Returns
    -------
    in_worker : bool
        True when the current process is not the MainProcess.
    """
    return multiprocessing.current_process().name != 'MainProcess'


def _pool_ping(_):
    """No-op used to warm a freshly forked pool.

    Parameters
    ----------
    _ : object
        Ignored worker argument.

    Returns
    -------
    result : None
        Always None.
    """
    return None


def start_worker_pool(n_cpu):
    """Fork workers before any OpenMP/Numba work runs in this process.

    Linux Pool uses fork(). If LLVM OpenMP is already live (Numba
    parallel=True, or a warmed parallel kernel), each child prints
    ``Terminating: fork() called from a process already using GNU OpenMP``
    and exits. Bind the module-level ``pool`` before the first map so
    workers inherit the name.

    Parameters
    ----------
    n_cpu : int
        Requested pool size; values below 1 become 1.

    Returns
    -------
    pool : multiprocessing.Pool
        The module-level worker pool.
    """
    global pool
    n_cpu = max(int(n_cpu or 1), 1)
    _fmphot_threads.pin_thread_env()
    _fmphot_threads.limit_native_threads(1)
    pool = multiprocessing.Pool(
        processes=n_cpu, initializer=_fmphot_threads.init_worker)
    pool.map(_pool_ping, range(n_cpu), chunksize=1)
    return pool


def _use_model_pool(im_ind):
    """Whether modelfn should pool.map. Safe if ``pool`` was never bound.

    Parameters
    ----------
    im_ind : sequence or None
        Image indices to model.

    Returns
    -------
    use_pool : bool
        True when a live pool exists and more than one image is
        requested outside a worker.
    """
    if im_ind is None or len(im_ind) <= 1 or _in_worker():
        return False
    return globals().get('pool') is not None


COORD_CACHE_MAX = 256


def _coord_store(name):
    """Return a per-process LRU dict for RA/Dec or spline xy.

    Parameters
    ----------
    name : str
        ``all_data`` key (``_radec`` or ``_xy``).

    Returns
    -------
    store : OrderedDict
        LRU cache.
    """
    store = all_data.get(name)
    if not isinstance(store, OrderedDict):
        store = OrderedDict(store) if store else OrderedDict()
        all_data[name] = store
    return store


def _cache_get(store, key):
    """Return a cached value and mark it most-recently used.

    Parameters
    ----------
    store : OrderedDict
        LRU cache.
    key : hashable
        Cache key.

    Returns
    -------
    value : object or None
        Cached value, or None on miss.
    """
    if key not in store:
        return None
    store.move_to_end(key)
    return store[key]


def _cache_put(store, key, value, maxlen=None):
    """Insert a value, evicting the oldest entries if needed.

    Parameters
    ----------
    store : OrderedDict
        LRU cache.
    key : hashable
        Cache key.
    value : object
        Value to store.
    maxlen : int or None, optional
        Maximum entries. Default is ``COORD_CACHE_MAX``.
    """
    if maxlen is None:
        maxlen = int(COORD_CACHE_MAX)
    store[key] = value
    store.move_to_end(key)
    while len(store) > maxlen:
        store.popitem(last=False)


def _oversampled_radec(i):
    """RA/Dec on the FFT grid, computed on demand (not stored for all frames).

    Parameters
    ----------
    i : int
        Image index.

    Returns
    -------
    ras, decs : ndarray
        float32 RA/Dec meshes on the padded oversampled grid.
    """
    store = _coord_store("_radec")
    hit = _cache_get(store, i)
    if hit is not None:
        return hit
    subxs, subys = oversampled_pixel_grid(
        all_data["pix_xy"][i], settings["padsize"],
        settings["oversample"], settings["patch"])
    ras, decs = all_data["wcs"][i].wcs_pix2world(subxs, subys, 1)
    ras = array(ras, dtype=float32)
    decs = array(decs, dtype=float32)
    _cache_put(store, i, (ras, decs))
    return ras, decs


def _native_radec(i):
    """Native-pixel RA/Dec mesh for one stamp.

    Parameters
    ----------
    i : int
        Image index.

    Returns
    -------
    ras, decs : ndarray
        World coordinates of each native stamp pixel.
    """
    pix_xy = all_data["pix_xy"][i]
    patch = settings["patch"]
    subxs = arange(patch, dtype=float64)
    subys = arange(patch, dtype=float64)
    subxs -= median(subxs)
    subys -= median(subys)
    subxs += pix_xy[0]
    subys += pix_xy[1]
    subxs, subys = meshgrid(subxs, subys)
    return all_data["wcs"][i].wcs_pix2world(subxs, subys, 1)


def _spline_xy(i, parsed):
    """Sky-to-spline coordinates, cached while dRA/dDec are unchanged.

    Parameters
    ----------
    i : int
        Image index.
    parsed : dict
        Current parameters; uses ``dRA[i]`` and ``dDec[i]``.

    Returns
    -------
    xs, ys : ndarray
        Spline-sample coordinates on the padded grid.
    """
    store = _coord_store("_xy")
    dra = parsed["dRA"][i]
    ddec = parsed["dDec"][i]
    hit = _cache_get(store, i)
    if hit is not None and hit[2] == dra and hit[3] == ddec:
        return hit[0], hit[1]
    ras, decs = _oversampled_radec(i)
    xs, ys = spline_sample_coords(ras, decs,
        settings["RA0"][i], settings["Dec0"][i], dra, ddec,
        settings["splinepixelscale"], settings["splineradius"])
    _cache_put(store, i, (xs, ys, dra, ddec))
    return xs, ys


def make_pixelized_PSF(parsed, i):
    """Sample the oversampled PRF onto the native stamp at the SN.

    Parameters
    ----------
    parsed : dict
        Parameters with ``pt_RA`` and ``pt_Dec``.
    i : int
        Image index.

    Returns
    -------
    pixelized_psf : ndarray
        ``(patch, patch)`` native-pixel PRF.
    """

    icoord, jcoord = stamp_ij_from_sky(
        parsed["pt_RA"][i], parsed["pt_Dec"][i],
        all_data["wcs"][i], all_data["pix_xy"][i], settings["patch"])

    j2d, i2d = meshgrid(arange(settings["patch"], dtype=float64)*settings["oversample"],
                        arange(settings["patch"], dtype=float64)*settings["oversample"])

    psfsize = len(all_data["psf_subpixelized"][settings["psfs"][i]])

    i2d -= icoord*settings["oversample"] - floor(psfsize/2.)
    j2d -= jcoord*settings["oversample"] - floor(psfsize/2.)


    i1d = reshape(i2d, settings["patch"]**2)
    j1d = reshape(j2d, settings["patch"]**2)

    psf_filt = all_data["psf_filtered"][settings["psfs"][i]]
    pixelized_psf = map_quadratic(psf_filt, i1d, j1d, already_filtered=True)
    pixelized_psf = reshape(pixelized_psf, [settings["patch"], settings["patch"]])

    return pixelized_psf


def make_pixelized_PSF_at(parsed, i, ra, dec):
    """Sample the PRF at an arbitrary sky position in one frame.

    Applies the same per-frame dither as the SN so host point
    sources stay locked to the galaxy spline.

    Parameters
    ----------
    parsed : dict
        Parameters with ``dRA`` and ``dDec``.
    i : int
        Image index.
    ra, dec : float
        Catalog right ascension and declination in degrees.

    Returns
    -------
    pixelized_psf : ndarray
        ``(patch, patch)`` native-pixel PRF.
    """
    tmp = {
        "pt_RA": array(parsed["pt_RA"], dtype=float64, copy=True),
        "pt_Dec": array(parsed["pt_Dec"], dtype=float64, copy=True),
    }
    tmp["pt_RA"][i] = float(ra) + float(parsed["dRA"][i])
    tmp["pt_Dec"][i] = float(dec) + float(parsed["dDec"][i])
    return make_pixelized_PSF(tmp, i)


def _extra_source_stamp(i, parsed):
    """Sum of catalog point sources stored on ``settings``.

    Parameters
    ----------
    i : int
        Image index.
    parsed : dict
        Current parameters (dithers).

    Returns
    -------
    extra : ndarray
        ``(patch, patch)`` host point-source model, or zeros.
    """
    sources = settings.get("extra_sources") or []
    amps = settings.get("extra_ampl")
    patch = int(settings["patch"])
    extra = zeros((patch, patch), dtype=float64)
    if not sources or amps is None:
        return extra
    pam = all_data["pixel_area_map"][i]
    for src, amp in zip(sources, amps):
        if not amp:
            continue
        extra += (make_pixelized_PSF_at(parsed, i, src["ra"], src["dec"])
                  / pam) * float(amp)
    return extra


def _galaxy_sn_stamp(i, parsed):
    """Galaxy+SN stamp without a sky pedestal.

    Parameters
    ----------
    i : int
        Image index.
    parsed : dict
        Named fit parameters.

    Returns
    -------
    convolved_model : ndarray
        ``(patch, patch)`` model, no sky.
    """
    xs1D, ys1D = _spline_xy(i, parsed)
    subsampled_model = map_quadratic(parsed["coeffs"], xs1D, ys1D)
    subsampled_model = reshape(subsampled_model,
        [settings["padsize"], settings["padsize"]])
    subsampled_convolved_model = rfft_convolve(
        subsampled_model, all_data["psf_FFTs"][settings["psfs"][i]])
    convolved_model = subsampled_convolved_model[
        settings["oversample2"]::settings["oversample"],
        settings["oversample2"]::settings["oversample"]]
    convolved_model = convolved_model[:settings["patch"], :settings["patch"]]
    if settings["epochs"][i] > 0:
        pixelized_psf = make_pixelized_PSF(parsed, i)
        convolved_model += (
            (pixelized_psf / all_data["pixel_area_map"][i])
            * (parsed["SN_ampl"][settings["epochs"][i] - 1]))
    convolved_model += _extra_source_stamp(i, parsed)
    return convolved_model


def _sky_one_image(args):
    """Sky pedestal for one image from the galaxy+SN model.

    Parameters
    ----------
    args : tuple
        ``(i, parsed)``.

    Returns
    -------
    i : int
        Image index.
    sky : float
        Faint-pixel sky estimate.
    """
    i, parsed = args
    model = _galaxy_sn_stamp(i, parsed)
    if any(all_data["invvars"][i] != 0):
        sky = stamp_sky_from_faint_pixels(
            all_data["scidata"][i], model, all_data["invvars"][i])
    else:
        sky = 0.
    return i, float(sky)


def stamp_median_skies(scidata, invvars, indices):
    """Per-frame sky from the median of weighted stamp pixels.

    Parameters
    ----------
    scidata : sequence of ndarray
        Science stamps.
    invvars : sequence of ndarray
        Inverse-variance stamps.
    indices : sequence of int
        Frames to measure.

    Returns
    -------
    skies : dict
        ``{image_index: sky}``.
    """
    skies = {}
    for i in indices:
        sci = array(scidata[i], dtype=float64)
        inv = array(invvars[i], dtype=float64)
        good = inv > 0
        skies[int(i)] = float(median(sci[good])) if any(good) else 0.0
    return skies


def linear_galaxy_step(P, fit_inds, skies=None, ridge_frac=1.0e-4):
    """One linear least-squares update of the spline coefficients.

    With dithers and sky frozen the galaxy is linear in the
    coefficients. Levenberg–Marquardt from a ``flux_scale`` start
    often rejects every step; this takes the Newton step with a
    small ridge.

    Parameters
    ----------
    P : array-like
        Packed parameter vector.
    fit_inds : sequence of int
        Images used in the solve.
    skies : dict or None, optional
        Frozen sky pedestals. ``None`` uses stamp medians.
    ridge_frac : float, optional
        Fraction of mean ``JtJ`` diagonal added as ridge.
        Default is ``1e-4``.

    Returns
    -------
    P : ndarray
        Updated parameter vector.
    chi2 : float
        Training χ² after the step.
    chi2_before : float
        Training χ² before the step.
    """
    from numpy import linalg
    from fmphot.analysis.photometry.optimizer import (
        accumulate_normal_eqns, get_pad_params, get_unpad_params)

    fit_inds = list(fit_inds)
    P = array(P, dtype=float64)
    P0 = array(P, dtype=float64, copy=True)
    if skies is None:
        skies = stamp_median_skies(
            all_data['scidata'], all_data['invvars'], fit_inds)
    batches = galaxy_fit_batches(fit_inds, settings)
    gal_scale = _zero_miniscale()
    gal_scale['coeffs'] = reshape_coeffs(
        ones(settings['n_coeff']) * 1.0e2, radius=settings['splineradius'])
    miniscale = unparseP(gal_scale, settings)
    passdata = (list(fit_inds), {'frozen_sky': skies})

    def _prep_frozen(params, batch):
        return (list(batch), {'frozen_sky': {i: skies[i] for i in batch}})

    pulls0 = pull_FN_lm(P, [passdata])
    chi2_before = float(dot(pulls0, pulls0))
    print('Linear galaxy solve on {0} frames, n_coeff={1}, '
          'χ² before={2:.6g}'.format(
              len(fit_inds), settings['n_coeff'], chi2_before))
    print('Accumulating normal equations', time.asctime())
    JtJ, Jtr = accumulate_normal_eqns(
        pull_FN_lm, P, miniscale, batches, pool=globals().get('pool'),
        prepare_passdata=_prep_frozen, verbose=True)
    print('Done accumulation', time.asctime())
    JtJ = array(JtJ, dtype=float64, copy=True)
    JtJ.flat[::len(JtJ) + 1] += float(ridge_frac) * float(mean(diag(JtJ)))
    delta = -linalg.solve(JtJ, Jtr)
    P = get_pad_params(get_unpad_params(P, miniscale) + delta, miniscale, P)
    pulls = pull_FN_lm(P, [passdata])
    chi2 = float(dot(pulls, pulls))
    print('Linear galaxy χ² after={0:.6g}  ratio={1:.4g}'.format(
        chi2, chi2 / chi2_before if chi2_before else nan))
    if chi2_before and chi2 > chi2_before:
        print('WARNING: linear galaxy step increased χ²; keeping the '
              'pre-step coefficients')
        return array(P0, dtype=float64), chi2_before, chi2_before
    return P, chi2, chi2_before


def linear_sn_step(P, sn_inds, skies=None, ridge_frac=0.0):
    """One linear least-squares update of the SN amplitudes.

    With galaxy, dithers, and sky frozen the point-source model is
    linear in ``SN_ampl``. Levenberg–Marquardt from a large start
    can stall the same way the galaxy LM did.

    Parameters
    ----------
    P : array-like
        Packed parameter vector.
    sn_inds : sequence of int
        Science images used in the solve.
    skies : dict or None, optional
        Frozen sky pedestals. ``None`` evaluates them at ``P``.
    ridge_frac : float, optional
        Fraction of mean ``JtJ`` diagonal added as ridge.
        Default is 0.

    Returns
    -------
    P : ndarray
        Updated parameter vector.
    chi2 : float
        Science χ² after the step.
    chi2_before : float
        Science χ² before the step.
    Cmat : ndarray or None
        ``(n_epoch, n_epoch)`` covariance ``inv(JtJ)``, or
        ``None`` if inversion failed.
    """
    from numpy import linalg
    from fmphot.analysis.photometry.optimizer import (
        accumulate_normal_eqns, get_pad_params, get_unpad_params)

    sn_inds = list(sn_inds)
    P = array(P, dtype=float64)
    n_epoch = int(settings["n_epoch"])
    if not sn_inds or n_epoch < 1:
        return P, nan, nan, None
    if skies is None:
        skies = compute_frozen_sky(P, sn_inds)
    sn_scale = _zero_miniscale()
    sn_scale["SN_ampl"] = ones(n_epoch, dtype=float64) * float(
        settings.get("flux_scale", 1.0))
    miniscale = unparseP(sn_scale, settings)
    passdata = (list(sn_inds), {"frozen_sky": skies})

    def _prep_frozen(params, batch):
        return (list(batch), {"frozen_sky": {i: skies[i] for i in batch}})

    pulls0 = pull_FN_lm(P, [passdata])
    chi2_before = float(dot(pulls0, pulls0))
    print("Linear SN solve on {0} frames, n_epoch={1}, "
          "χ² before={2:.6g}".format(len(sn_inds), n_epoch, chi2_before))
    JtJ, Jtr = accumulate_normal_eqns(
        pull_FN_lm, P, miniscale, [sn_inds], pool=globals().get("pool"),
        prepare_passdata=_prep_frozen, verbose=True)
    JtJ = array(JtJ, dtype=float64, copy=True)
    if ridge_frac:
        JtJ.flat[::len(JtJ) + 1] += float(ridge_frac) * float(mean(diag(JtJ)))
    delta = -linalg.solve(JtJ, Jtr)
    P = get_pad_params(get_unpad_params(P, miniscale) + delta, miniscale, P)
    pulls = pull_FN_lm(P, [passdata])
    chi2 = float(dot(pulls, pulls))
    print("Linear SN χ² after={0:.6g}  ratio={1:.4g}".format(
        chi2, chi2 / chi2_before if chi2_before else nan))
    try:
        Cmat = linalg.inv(JtJ)
    except linalg.LinAlgError:
        Cmat = None
        print("WARNING: SN Cmat inversion failed")
    return P, chi2, chi2_before, Cmat


def compute_frozen_sky(params, im_ind):
    """Evaluate sky pedestals at the current parameters.

    Parameters
    ----------
    params : array-like
        Packed parameter vector.
    im_ind : list of int
        Images to evaluate.

    Returns
    -------
    skies : dict
        ``{image_index: sky}``.
    """
    parsed = parseP(array(params), settings)
    jobs = [(i, parsed) for i in im_ind]
    if _use_model_pool(im_ind):
        pairs = globals()['pool'].map(_sky_one_image, jobs)
    else:
        pairs = [_sky_one_image(j) for j in jobs]
    return dict(pairs)


def _prepare_galaxy_passdata(params, batch):
    """Attach frozen skies to a galaxy-Jacobian batch.

    Parameters
    ----------
    params : array-like
        Packed parameter vector.
    batch : list of int
        Image indices in this Jacobian batch.

    Returns
    -------
    passdata : tuple
        ``(batch, {"frozen_sky": skies})``.
    """
    return (list(batch), {"frozen_sky": compute_frozen_sky(params, list(batch))})


def indiv_model(args):
    """Build the galaxy+SN model for one image.

    Parameters
    ----------
    args : tuple
        ``(i, parsed, just_pt_flux)`` or
        ``(i, parsed, just_pt_flux, frozen_sky)``.

    Returns
    -------
    convolved_model : ndarray
        ``(patch, patch)`` model, including a faint-pixel sky
        pedestal unless ``just_pt_flux`` is set.
    """
    if len(args) == 4:
        i, parsed, just_pt_flux, frozen_sky = args
    else:
        i, parsed, just_pt_flux = args
        frozen_sky = None

    if just_pt_flux:
        pixelized_psf = make_pixelized_PSF(parsed, i)
        if settings["epochs"][i] > 0:
            convolved_model = (pixelized_psf/all_data["pixel_area_map"][i])*(parsed["SN_ampl"][settings["epochs"][i] - 1])
        else:
            convolved_model = pixelized_psf*0.
        return convolved_model

    convolved_model = _galaxy_sn_stamp(i, parsed)

    if frozen_sky is not None and i in frozen_sky:
        sky_estimate = frozen_sky[i]
    elif any(all_data["invvars"][i] != 0):
        sky_estimate = stamp_sky_from_faint_pixels(
            all_data["scidata"][i], convolved_model, all_data["invvars"][i])
    else:
        sky_estimate = 0.

    convolved_model += sky_estimate

    return convolved_model

def modelfn(parsed, im_ind = None, just_pt_flux = 0, frozen_sky=None):#, all_data, settings):
    """Construct the model.

    Parameters
    ----------
    parsed : dict
        Named fit parameters.
    im_ind : list of int or None, optional
        Images to model. ``None`` uses every image.
    just_pt_flux : int, optional
        If nonzero, return only the point-source component.
    frozen_sky : dict or None, optional
        If set, use these sky pedestals instead of estimating
        them from the current model.

    Returns
    -------
    models : ndarray
        Stack of ``(patch, patch)`` models, one per image.
    """

    if im_ind == None:
        im_ind = list(range(settings["n_img"]))

    args = [(i, parsed, just_pt_flux, frozen_sky) for i in im_ind]
    if not _use_model_pool(im_ind):
        return array([indiv_model(item) for item in args])
    models = globals()['pool'].map(indiv_model, args)
    return array(models)

def default_im_ind(im_ind):
    """Normalize an image-index argument to a list.

    Parameters
    ----------
    im_ind : list of int or int or None
        Requested images. ``None`` means all; an int is wrapped.

    Returns
    -------
    im_ind : list of int
        Image indices.
    """
    if im_ind == None:
        im_ind = list(range(settings["n_img"]))
    if type(im_ind) == int:
        im_ind = [im_ind]
    return im_ind

def pull_FN(parsed, im_ind = None, frozen_sky=None):
    """Weighted residuals plus SN-centroid prior pulls.

    Parameters
    ----------
    parsed : dict
        Named fit parameters.
    im_ind : list of int or int or None, optional
        Images to include. ``None`` uses every image.
    frozen_sky : dict or None, optional
        If set, use these sky pedestals while forming the model.

    Returns
    -------
    pulls : ndarray
        Flattened pixel pulls concatenated with dRA/dDec priors.
    """
    im_ind = default_im_ind(im_ind)

    models = modelfn(parsed, im_ind = im_ind, frozen_sky=frozen_sky)

    pulls = []
    for i, im in enumerate(im_ind):
        pulls.append((all_data["scidata"][im] - models[i])*sqrt(all_data["invvars"][im]))

    pulls = array(pulls)
    pulls = reshape(pulls, settings["patch"]**2 * len(im_ind))

    dRA_arcsec = (parsed["pt_RA"] - settings["RA0"])*cos(settings["Dec0"]/57.2957795)*3600.
    dDec_arcsec = (parsed["pt_Dec"] - settings["Dec0"])*3600.

    pulls = concatenate((pulls, dRA_arcsec/settings["SN_centroid_prior_arcsec"], dDec_arcsec/settings["SN_centroid_prior_arcsec"]))
    return pulls


def pull_FN_wrapper(P, im_ind_wrap, makechi2 = 0):
    """For L-M.

    Parameters
    ----------
    P : array-like
        Packed parameter vector.
    im_ind_wrap : list
        ``[im_ind]`` or ``[(im_ind, extra)]`` where ``extra`` may
        contain ``frozen_sky``.
    makechi2 : int, optional
        If nonzero, return chi-squared instead of the residual
        vector. Default is 0.

    Returns
    -------
    pulls : ndarray or float
        Residual vector, or ``dot(pulls, pulls)`` if ``makechi2``.
    """
    im_ind, frozen_sky = _unwrap_im_ind(im_ind_wrap)

    parsed = parseP(P, settings)
    pulls = pull_FN(parsed, im_ind, frozen_sky=frozen_sky)

    if makechi2:
        return dot(pulls, pulls)
    else:
        return pulls


def pull_FN_lm(P, im_ind_wrap=None, makechi2=0):
    """residfn for miniLM, including the pooled Jacobian call convention.

    Parameters
    ----------
    P : array-like or tuple
        Packed parameters, or ``(P, im_ind_wrap)`` when the pool
        maps a single argument.
    im_ind_wrap : list or None, optional
        Wrapper around the image-index list. Default is None.
    makechi2 : int, optional
        Passed through to ``pull_FN_wrapper``. Default is 0.

    Returns
    -------
    pulls : ndarray or float
        Residual vector or chi-squared, as from ``pull_FN_wrapper``.
    """
    if im_ind_wrap is None:
        P, im_ind_wrap = P
    return pull_FN_wrapper(P, im_ind_wrap, makechi2)


def _unwrap_im_ind(im_ind_wrap):
    """Split image indices and optional Jacobian extras.

    Parameters
    ----------
    im_ind_wrap : list
        ``[im_ind]`` or ``[(im_ind, extra)]``.

    Returns
    -------
    im_ind : list of int
        Image indices.
    frozen_sky : dict or None
        Frozen sky pedestals, if provided.
    """
    payload = im_ind_wrap[0]
    frozen_sky = None
    if (isinstance(payload, tuple) and len(payload) == 2
            and isinstance(payload[1], dict)):
        im_ind, extra = payload
        frozen_sky = extra.get("frozen_sky")
    else:
        im_ind = payload
    if type(im_ind) != list:
        im_ind = list(im_ind)
    return im_ind, frozen_sky

def _centroid_one_image(args):
    """LM-fit dRA/dDec for a single image.

    Parameters
    ----------
    args : tuple
        ``(i, P)`` image index and packed starting parameters.

    Returns
    -------
    i : int
        Image index.
    dRA : float
        Fitted RA offset for that image.
    dDec : float
        Fitted Dec offset for that image.
    """
    i, P = args
    P = array(P, dtype=float64, copy=True)
    tmp_dpos = zeros(settings["n_img"], dtype=float64)
    tmp_dpos[i] = 0.1
    miniscale_parsed = dict(
        coeffs=reshape_coeffs(zeros(settings["n_coeff"]),
            radius=settings["splineradius"]),
        SN_ampl=zeros(settings["n_epoch"], dtype=float64),
        sndRA_offset=0,
        sndDec_offset=0,
        dRA=tmp_dpos,
        dDec=tmp_dpos)
    miniscale = unparseP(miniscale_parsed, settings)
    P_i, F, C = miniLM_new(ministart=P, miniscale=miniscale,
        residfn=pull_FN_lm, passdata=[i], verbose=False, maxiter=2)
    parsed_i = parseP(P_i, settings)
    return i, parsed_i["dRA"][i], parsed_i["dDec"][i]


def _zero_miniscale():
    """Return an all-zero LM ``miniscale`` parameter dictionary.

    Returns
    -------
    miniscale_parsed : dict
        Zero spline, SN, offset, and dither scales.
    """
    return dict(
        coeffs=reshape_coeffs(zeros(settings["n_coeff"]),
            radius=settings["splineradius"]),
        SN_ampl=zeros(settings["n_epoch"], dtype=float64),
        sndRA_offset=0,
        sndDec_offset=0,
        dRA=zeros(settings["n_img"], dtype=float64),
        dDec=zeros(settings["n_img"], dtype=float64))


def _dither_cache_key(P):
    """Hash dRA/dDec so the galaxy ``JtJ`` can be reused after iter 0.

    Centroiding runs only on the first outer iteration. Later galaxy
    fits see the same dithers, so the linear ``J.T J`` is unchanged.

    Parameters
    ----------
    P : array-like
        Packed parameter vector.

    Returns
    -------
    key : tuple
        ``(dRA.tobytes(), dDec.tobytes())``.
    """
    parsed = parseP(array(P), settings)
    return (array(parsed['dRA'], dtype=float64).tobytes(),
            array(parsed['dDec'], dtype=float64).tobytes())


def _target_radec(settings):
    """Return the transient RA/Dec stored on ``settings``.

    Parameters
    ----------
    settings : dict
        Flat fitter settings. ``RA0`` / ``Dec0`` may be scalars
        or per-image arrays.

    Returns
    -------
    ra, dec : float
        Degrees.
    """
    ra = settings["RA0"]
    dec = settings["Dec0"]
    if hasattr(ra, "__len__") and not isinstance(ra, (str, bytes)):
        return float(ra[0]), float(dec[0])
    return float(ra), float(dec)


def _apply_host_model(payload):
    """Set host PRFs on this process (parent or forked worker).

    Parameters
    ----------
    payload : tuple
        ``(sources, amps)``.

    Returns
    -------
    pid : int
        ``os.getpid()`` so the parent can confirm every worker
        received the catalog.
    """
    sources, amps = payload
    settings["extra_sources"] = list(sources)
    settings["extra_ampl"] = array(amps, dtype=float64)
    return int(os.getpid())


def broadcast_host_model(sources, amps):
    """Publish host PRFs to the parent and every idle pool worker.

    Forked workers keep a copy of ``settings`` from pool start, so
    in-place updates in the parent are invisible to Jacobian
    accumulation. This sends the catalog to each worker PID.

    Parameters
    ----------
    sources : sequence of dict
        Host catalog (``name``, ``ra``, ``dec``).
    amps : array-like
        Shared PRF amplitudes.

    Returns
    -------
    n_workers : int
        Distinct worker PIDs that applied the catalog.
    """
    payload = (list(sources), array(amps, dtype=float64).copy())
    _apply_host_model(payload)
    workers = globals().get("pool")
    if workers is None:
        return 0
    n_cpu = max(int(settings.get("n_cpu", 1) or 1), 1)
    seen = set()
    for _ in range(6):
        pids = workers.map(_apply_host_model, [payload] * n_cpu, chunksize=1)
        seen.update(int(pid) for pid in pids)
        if len(seen) >= n_cpu:
            break
    print("Broadcast {0} host PRFs to {1} workers".format(
        len(sources), len(seen)))
    return len(seen)


def write_host_catalog(path, sources, amps, sn_ra, sn_dec):
    """Write the fitted host-PRF catalog.

    Parameters
    ----------
    path : str
        Output text path.
    sources : sequence of dict
        Detected sources.
    amps : array-like
        Fitted amplitudes.
    sn_ra, sn_dec : float
        Transient coordinates in degrees.

    Returns
    -------
    None
    """
    from fmphot.analysis.photometry.full_sub_test import (
        _write_catalog, sky_sep_arcsec)
    _write_catalog(path, sources, amps, sn_ra, sn_dec)
    for src, amp in zip(sources, amps):
        print("  {0} amp={1:.4g}  {2:.2f}\" from SN".format(
            src["name"], float(amp),
            sky_sep_arcsec(src["ra"], src["dec"], sn_ra, sn_dec)))


def fit_host_prfs(parsed, fit_inds, skies):
    """Detect leftover host PRFs on templates and freeze their amplitudes.

    Builds a median residual after the template spline, always keeps
    the host nucleus, never places a PRF at the transient, prunes
    weak field sources, and iterates shared amplitudes with the
    spline. The catalog is broadcast to workers so later galaxy
    and SN solves include the host model.

    Parameters
    ----------
    parsed : dict
        Current named parameters (galaxy + dithers locked).
    fit_inds : sequence of int
        Template frames used for detection and amplitude solves.
    skies : dict
        Frozen sky pedestals.

    Returns
    -------
    parsed : dict
        Parameters after the host-PRF / spline iteration.
    """
    from fmphot.analysis.photometry.full_sub_test import (
        DEFAULT_NUCLEUS, coord_degrees, detect_residual_sources,
        fit_extra_amplitudes, prune_weak_sources, refine_nucleus_on_median)
    from fmphot.analysis.photometry.optimizer import save_img
    from fmphot.analysis.photometry.spline_scan import median_residual_stamp
    import fmphot.analysis.photometry.fit as fit_mod

    fit_inds = list(fit_inds)
    sn_ra, sn_dec = _target_radec(settings)
    if settings.get("nucleus_ra") is None or settings.get("nucleus_dec") is None:
        nucleus_ra, nucleus_dec = coord_degrees(*DEFAULT_NUCLEUS)
    else:
        nucleus_ra = float(settings["nucleus_ra"])
        nucleus_dec = float(settings["nucleus_dec"])
    max_sources = int(settings.get("max_host_prfs", 15) or 15)

    print("Detecting host PRFs on {0} template residuals".format(len(fit_inds)))
    models = modelfn(parsed, im_ind=fit_inds)
    resid = array([
        array(all_data["scidata"][i], dtype=float64) - models[k]
        for k, i in enumerate(fit_inds)])
    inv = array([array(all_data["invvars"][i], dtype=float64)
                 for i in fit_inds])
    median = median_residual_stamp(resid, inv)
    basedir = settings.get("base_dir")
    if basedir:
        save_img(median.astype(float32),
                 os.path.join(basedir, "template_residual_spline.fits"))

    nuc_ra, nuc_dec = refine_nucleus_on_median(
        median, nucleus_ra, nucleus_dec, fit_mod, fit_inds[0])
    sources = detect_residual_sources(
        median, sn_ra, sn_dec, nuc_ra, nuc_dec, fit_mod,
        fit_inds[0], max_sources=max_sources)
    print("Host PRF catalog ({0} sources, nucleus refined)".format(len(sources)))
    amps = zeros(len(sources), dtype=float64)
    broadcast_host_model(sources, amps)
    P = unparseP(parsed, settings)
    for it in range(3):
        amps = fit_extra_amplitudes(fit_mod, parsed, fit_inds, skies)
        if it == 0:
            sources, amps = prune_weak_sources(sources, amps)
            print("Kept {0} host PRFs after pruning".format(len(sources)))
        broadcast_host_model(sources, amps)
        P, chi2_joint, _ = linear_galaxy_step(P, fit_inds, skies=skies)
        parsed = parseP(P, settings)
        print("Host-PRF iteration {0} χ²={1:.6g}".format(it, chi2_joint))
    amps = fit_extra_amplitudes(fit_mod, parsed, fit_inds, skies)
    broadcast_host_model(sources, amps)
    for src, amp in zip(sources, amps):
        src["amp"] = float(amp)
    if basedir:
        models = modelfn(parsed, im_ind=fit_inds)
        resid = array([
            array(all_data["scidata"][i], dtype=float64) - models[k]
            for k, i in enumerate(fit_inds)])
        host_med = median_residual_stamp(resid, inv)
        save_img(host_med.astype(float32),
                 os.path.join(basedir, "template_residual_host.fits"))
        write_host_catalog(
            os.path.join(basedir, "host_sources.txt"),
            sources, amps, sn_ra, sn_dec)
    return parsed


def LM_fit_for_centroids(parsed):
    """Template-only galaxy, then SN amplitudes; return SN covariance.

    Iteration 0: linear galaxy at dither 0, lock per-frame dithers,
    linear galaxy again, then linear SN at the input coordinates.
    Later iterations reuse the galaxy and dithers and only re-solve
    SN amplitudes.

    Parameters
    ----------
    parsed : dict
        Current named parameters.

    Returns
    -------
    parsed : dict
        Updated parameters after galaxy, centroid, and SN fits.
    Cmat : ndarray or None
        SN-amplitude covariance from the linear SN step, or None
        if inversion failed.
    """
    P = unparseP(parsed, settings)
    Cmat = None
    freeze = bool(settings.get("freeze_galaxy_on_templates", 1))
    if freeze:
        settings["fitSNoffset"] = 0
    fit_inds = choose_galaxy_fit_indices(settings, templates_only=freeze)
    sci_inds = science_indices(settings)
    batches = galaxy_fit_batches(fit_inds, settings)
    n_par = settings["n_coeff"]
    batch0 = batches[0] if batches else []
    j_gb = _estimate_jacobian_gb(
        settings["patch"]**2 * len(batch0) + 2 * settings["n_img"], n_par)
    print("Galaxy fit on {0}/{1} images in {2} batches, n_coeff={3}, "
          "batch Jacobian ~{4:.1f} GB".format(
        len(fit_inds), settings["n_img"], len(batches), n_par, j_gb))

    pulls = pull_FN(parsed, im_ind=fit_inds)
    print("chi^2 check before galaxy", dot(pulls, pulls))
    assert 1 - isnan(dot(pulls, pulls))

    do_iterative = settings["iterative_centroid"] or settings["n_img"] > 40
    skies = stamp_median_skies(
        all_data["scidata"], all_data["invvars"], fit_inds)

    if itr == 0:
        print("Running template-only linear galaxy solve", time.asctime())
        P, F, chi2_before = linear_galaxy_step(P, fit_inds, skies=skies)
        print("Linear chi^2", F, "before", chi2_before)
        if do_iterative:
            assert settings["fitSNoffset"] == 0
            print("Parallel centroiding {0} images".format(settings["n_img"]),
                time.asctime())
            results = pool.map(_centroid_one_image,
                [(i, P) for i in range(settings["n_img"])])
            parsed = parseP(P, settings)
            for i, dra, ddec in results:
                parsed["dRA"][i] = dra
                parsed["dDec"][i] = ddec
            P = unparseP(parsed, settings)
            print("Done centroiding", time.asctime())
        else:
            print("Running centroid-only fit", time.asctime())
            miniscale_parsed = dict(
                coeffs=reshape_coeffs(zeros(settings["n_coeff"]),
                    radius=settings["splineradius"]),
                SN_ampl=zeros(settings["n_epoch"], dtype=float64),
                sndRA_offset=0,
                sndDec_offset=0,
                dRA=zeros(settings["n_img"], dtype=float64) + 1e-1,
                dDec=zeros(settings["n_img"], dtype=float64) + 1e-1)
            miniscale = unparseP(miniscale_parsed, settings)
            P, F, NA = miniLM_new(
                ministart=P, miniscale=miniscale, residfn=pull_FN_lm,
                passdata=list(range(settings["n_img"])), verbose=False,
                maxiter=3, use_dense_J=True)
            print("LM chi^2", F)
        print("Re-solving galaxy after dithers locked", time.asctime())
        P, F, chi2_before = linear_galaxy_step(P, fit_inds, skies=skies)
        print("Done galaxy fit", time.asctime())
        print("Linear chi^2", F, "before", chi2_before)
        if settings.get("fit_host_prfs"):
            parsed = parseP(P, settings)
            parsed = fit_host_prfs(parsed, fit_inds, skies)
            P = unparseP(parsed, settings)
    else:
        print("Reusing galaxy spline and dithers from iteration 0")

    sn_inds = sci_inds if (freeze and sci_inds) else list(range(settings["n_img"]))
    print("Running SN-only linear fit on {0} science images".format(
        len(sn_inds)), time.asctime())
    P, F, chi2_sn0, Cmat = linear_sn_step(P, sn_inds)
    print("Done SN fit", time.asctime())
    print("Linear SN chi^2", F, "before", chi2_sn0)
    if Cmat is None:
        print("WARNING: SN Cmat inversion failed")

    parsed = parseP(P, settings)
    print('parsed["sndRA_offset"], parsed["sndDec_offset"]', parsed["sndRA_offset"], parsed["sndDec_offset"])

    pulls = pull_FN(parsed, im_ind=fit_inds)
    print("iteration ", itr, " subset chi^2 after SN", dot(pulls, pulls))

    return parsed, Cmat

def time_to_stop(parsed, last_flux, chi2, last_chi2, settings, itr):
    """Decide whether the outer photometry loop should exit.

    Parameters
    ----------
    parsed : dict
        Current parameters; uses ``SN_ampl``.
    last_flux : ndarray
        SN amplitudes from the previous iteration.
    chi2 : float
        Current subset chi-squared.
    last_chi2 : float
        Previous subset chi-squared.
    settings : dict
        Fit settings; uses ``n_iter``.
    itr : int
        Completed iteration count.

    Returns
    -------
    stop : int
        1 if max iterations or convergence is reached, else 0.
    """
    if itr >= settings["n_iter"]:
        print("Reached maximum iterations!")
        return 1
    if len(parsed["SN_ampl"]) == 0:
        if last_chi2 - chi2 < 0.01:
            print("Chi^2 converged for galaxy-only run!")
            return 1
    else:
        new_SN_ampl_with_floor = abs(parsed["SN_ampl"]) + abs(last_flux.max())
        old_SN_ampl_with_floor = abs(last_flux) + abs(last_flux.max())

        ampl_diff = abs(new_SN_ampl_with_floor/old_SN_ampl_with_floor).max()
        print("ampl_diff ", ampl_diff)

        if abs(ampl_diff - 1.) < 0.0001:
            return 1
    return 0

def run_phot(parfl):
    """Run the full forward-model photometry fit and write products.

    Parameters
    ----------
    parfl : str
        Path to ``fmphot.yaml`` or a legacy ``paramfile.txt``.
        Must include ``images``, ``epochs``, ``psfs``, ``RA0``,
        ``Dec0``, ``patch``, ``splineradius``, ``splinepixelscale``,
        ``oversample``, ``n_cpu``, ``n_iter``, ``base_dir``,
        ``fitSNoffset``, ``sndRA_offset``, ``sndDec_offset``,
        ``SN_centroid_prior_arcsec``, ``okaydqs``, and the usual
        per-image extension / PAM / errscale keys.
    """
    global settings, all_data, pool, parsed, itr, Cmat, _galaxy_j_cache

    settings = read_paramfile(parfl)
    settings = finish_settings(settings)
    _galaxy_j_cache = {}
    print('fmphot', __version__, 'n_cpu', settings.get('n_cpu'),
          'OMP_NUM_THREADS', os.environ.get('OMP_NUM_THREADS'),
          'OPENBLAS_NUM_THREADS', os.environ.get('OPENBLAS_NUM_THREADS'))

    print('Loading data')
    all_data = get_PSFs(settings)
    all_data = get_data(settings, all_data)

    basedir = settings["base_dir"]

    settings["flux_scale"] = scoreatpercentile(all_data["scidata"], 99)
    print('settings["flux_scale"]', settings["flux_scale"])

    pool = start_worker_pool(settings["n_cpu"])

    print('Warming numba interpolation kernels')
    map_quadratic(ones((7, 7)), array([2.0, 3.1]), array([2.0, 1.4]))
    spline_sample_coords(zeros((8, 8)), zeros((8, 8)), 0.0, 0.0, 0.0, 0.0,
        1.0e-4, 3)

    parsed = {}
    parsed["coeffs"] = reshape_coeffs(zeros(settings["n_coeff"]), radius = settings["splineradius"])
    parsed["dRA"] = zeros(settings["n_img"], dtype=float64)
    parsed["dDec"] = zeros(settings["n_img"], dtype=float64)
    parsed["sndRA_offset"] = settings["sndRA_offset"]
    parsed["sndDec_offset"] = settings["sndDec_offset"]
    parsed["SN_ampl"] = zeros(settings["n_epoch"], dtype=float64)
    parsed = parseP(unparseP(parsed, settings), settings)

    save_img(all_data["invvars"], os.path.join(basedir, "invvars.fits"))
    save_img(all_data["scidata"], os.path.join(basedir, "scidata.fits"))
    save_img(all_data["pixel_area_map"], os.path.join(basedir, "pixel_area_map_cutout.fits"))
    save_img([_native_radec(i)[0] for i in range(settings["n_img"])],
             os.path.join(basedir, "pixel_sampled_RAs.fits"))
    save_img([_native_radec(i)[1] for i in range(settings["n_img"])],
             os.path.join(basedir, "pixel_sampled_Decs.fits"))

    last_flux = zeros(len(parsed["SN_ampl"]), dtype=float64) - 2.
    last_chi2 = 1e101
    itr = 0
    chi2 = 1e100
    Cmat = None
    fit_inds = choose_galaxy_fit_indices(settings)

    while time_to_stop(parsed, last_flux, chi2, last_chi2, settings, itr) == 0:
        last_chi2 = chi2
        last_flux = parsed["SN_ampl"]

        parsed, Cmat = LM_fit_for_centroids(parsed)

        pulls = pull_FN(parsed, im_ind=fit_inds)
        chi2 = dot(pulls, pulls)
        print("iteration ", itr, " subset chi^2 ", chi2)
        print("SN_ampl", parsed["SN_ampl"])

        itr += 1

    assert itr > 0, "No iterations run!"

    print('Writing models and residuals (no data reload)')
    models = modelfn(parsed)
    save_img(models, os.path.join(basedir, "models.fits"))
    save_img([(all_data["scidata"][i] - models[i])*(all_data["invvars"][i] > 0) for i in range(settings["n_img"])], os.path.join(basedir, "residuals.fits"))
    pulls = array([(all_data["scidata"][i] - models[i])*sqrt(all_data["invvars"][i]) for i in range(settings["n_img"])])
    save_img(pulls, os.path.join(basedir, "pulls.fits"))

    pt_models = modelfn(parsed, just_pt_flux = 1)
    save_img(pt_models, os.path.join(basedir, "pt_models.fits"))

    try:
        SNCmat = extract_sn_cmat(Cmat, settings)
        print('Successfully parsed SNCmat')
    except Exception as exc:
        SNCmat = full((settings["n_epoch"], settings["n_epoch"]), nan)
        print('ERROR: could not form SNCmat ({0})'.format(exc))

    print('Dumping all_data, parsed, settings, SNCmat, Cmat into fit_results.pickle')
    pickle.dump([all_data, parsed, settings, SNCmat, Cmat], gzip.open(os.path.join(basedir, "fit_results.pickle"), 'w'))

    print("parsed ", parsed)
    print("SNCmat ", SNCmat)

    f = open(os.path.join(basedir, "results.txt"), 'w')

    f.write("version  " + str(__version__) + '\n')
    f.write("chi^2  " + str(chi2) + '\n')
    n_pixels = (array(all_data["invvars"]) > 0).sum()
    n_par = 0
    if Cmat is not None:
        try:
            n_par = len(Cmat)
        except Exception:
            n_par = 0
    f.write("Npixels  " + str(n_pixels) + '\n')
    f.write("DoF  " + str(n_pixels - n_par) + '\n')
    for pull_thresh in [5, 10, 20, 50]:
        f.write("Npixels_with_pull_gt_" + str(pull_thresh) + "  " + str(sum(abs(pulls) > pull_thresh)) + '\n')


    f.write('\n')
    for i in range(settings["n_epoch"]):
        amp = parsed["SN_ampl"][i]
        try:
            eamp = sqrt(SNCmat[i, i])
        except Exception:
            eamp = nan
        f.write("SN_A%s  %f  %f\n" % (settings["epoch_names"][i+1], amp, eamp))
        inds = where(array(settings["epochs"]) == i + 1)[0]
        if len(inds):
            psf_sum = float(sum(make_pixelized_PSF(parsed, int(inds[0]))))
            try:
                pixscale = abs(float(all_data["wcs"][int(inds[0])].wcs.cdelt[0])) * 3600.0
            except Exception:
                pixscale = IRAC_NATIVE_ARCSEC
        else:
            psf_sum = 1.0
            pixscale = IRAC_NATIVE_ARCSEC
        flux = sn_ampl_to_ujy(amp, psf_sum, pixscale)
        eflux = sn_ampl_to_ujy(eamp, psf_sum, pixscale) if eamp == eamp else nan
        f.write("SN_uJy_%s  %f  %f\n" % (settings["epoch_names"][i+1], flux, eflux))

    f.write('\n')



    for i in range(settings["n_epoch"]):
        inds = where(settings["epochs"] == i+1)

        f.write("MJD_%s  %f\n" % (settings["epoch_names"][i+1], mean(array(all_data["mjd"])[inds])))

    f.write('\n')
    f.write('\nCmat:\n')

    for i in range(settings["n_epoch"]):
        for j in range(settings["n_epoch"]):
            try:
                f.write(str(SNCmat[i,j]) + "  ")
            except Exception:
                f.write("nan  ")
        f.write('\n')

    try:
        SNWmat = linalg.inv(SNCmat)
    except Exception:
        SNWmat = SNCmat*0

    f.write('\nWmat:\n')
    for i in range(settings["n_epoch"]):
        for j in range(settings["n_epoch"]):
            try:
                f.write(str(SNWmat[i,j]) + "  ")
            except Exception:
                f.write("nan  ")
        f.write('\n')

    f.write("PARSED_JSON_BELOW\n")

    for key in parsed:
        try:
            parsed[key] = parsed[key].tolist()
        except:
            pass

    f.write(json.dumps(parsed) + '\n')

    f.close()
    pool.close()
    pool.join()

    print("Done!")


if __name__ == "__main__":
    run_phot(sys.argv[1])
