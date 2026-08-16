#!/usr/bin/env python
"""Rebuild models and residuals from a finished photometry pickle.

Reloads images with masked DQ bits, evaluates the stored galaxy+SN
model, and overwrites ``models.fits`` / ``residuals.fits``.
"""
from astropy.io import fits
from astropy.time import Time
from numpy import *
import gzip
import pickle
import sys
import tqdm
import os
import glob
import shutil

from numpy import *
from astropy.io import fits
import multiprocessing
import sys
import os
from scipy.ndimage.interpolation import map_coordinates
from scipy.interpolate import interp2d, SmoothBivariateSpline
from scipy.stats import scoreatpercentile
from astropy import wcs
from scipy import fftpack as ft
from fmphot.analysis.photometry.optimizer import save_img, miniLM_new, miniNM_new
import gzip
import pickle as pickle
import time
import json

def parse_line(line):
    """Parse one ``key value`` line from a legacy paramfile.

    Parameters
    ----------
    line : str
        Raw line; comments after ``#`` are stripped.

    Returns
    -------
    parsed : list or None
        ``[key, evaluated_value]``, or None if the line is empty.
    """
    parsed = line.split("#")[0]
    parsed = parsed.split(None)
    if len(parsed) > 1:
        parsed = [parsed[0], eval(" ".join(parsed[1:]))]
        return parsed
    else:
        return None

def read_paramfile(parfl):
    """Read in the settings.

    Parameters
    ----------
    parfl : str
        Path to a legacy ``paramfile.txt``.

    Returns
    -------
    settings : dict
        Key/value settings from non-empty lines.
    """

    f = open(parfl)
    lines = f.read().split('\n')
    f.close()

    settings = {}

    for line in lines:
        parsed = parse_line(line)
        if parsed != None:
            settings[parsed[0]] = parsed[1]

    return settings


def finish_settings(settings):
    """Finalize and check settings.

    Parameters
    ----------
    settings : dict
        Raw settings from ``read_paramfile``. Updated in place
        with ``n_img``, integer ``epochs``, and ``n_coeff``.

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

    for key in ["sciext", "errext", "dqext", "errscale", "pixel_area_map", "bad_pixel_list", "RA0", "Dec0", "psfs"]:
        if type(settings[key]) != list:
            settings[key] = [settings[key]]*settings["n_img"]

    if len(settings["psfs"]) == 1:
        settings["psfs"] = [settings["psfs"][0] for i in range(settings["n_img"])]

    for key in ["RA0", "Dec0"]:
        settings[key] = array(settings[key])

    for key in ["sciext", "errext", "dqext", "errscale", "pixel_area_map", "bad_pixel_list", "images", "epochs", "psfs"]:
        assert len(settings[key]) == settings["n_img"], key + " has wrong length!"

    print("Final settings:", settings)
    return settings

def robust_index(dat, i1, i2, j1, j2, fill_value = 0):
    """Slice ``dat[i1:i2, j1:j2]``, padding with ``fill_value`` off-edge.

    Parameters
    ----------
    dat : ndarray
        Two-dimensional image.
    i1, i2 : int
        Row slice bounds (half-open).
    j1, j2 : int
        Column slice bounds (half-open).
    fill_value : float, optional
        Value used in the padded border. Default is 0.

    Returns
    -------
    cutout : ndarray
        Patch of shape ``(i2 - i1, j2 - j1)``.
    """
    sh = dat.shape

    paddat = zeros([sh[0] + (i2 - i1)*2, sh[1] + (j2 - j1)*2], dtype=dat.dtype) + fill_value
    paddat[i2 - i1: i2 - i1 + sh[0], j2 - j1: j2 - j1 + sh[1]] = dat

    return paddat[i1 + (i2 - i1):i2 + (i2 - i1),
                  j1 + (j2 - j1):j2 + (j2 - j1)]


def read_image(im, pam, bad_pix_list, exts, settings, RA0, Dec0):
    """Reads patches from image files.

    Parameters
    ----------
    im : str
        Path to the science FITS.
    pam : str
        Pixel-area-map FITS path (extension 1).
    bad_pix_list : str
        Bad-pixel list path (currently unused).
    exts : sequence of int
        ``[sciext, errext, dqext]`` extension numbers.
    settings : dict
        Fit settings; uses ``patch``, ``padsize``, and spline keys.
    RA0 : float
        Stamp-center RA in degrees.
    Dec0 : float
        Stamp-center Dec in degrees.

    Returns
    -------
    data : list of ndarray
        Science, error, and DQ stamps.
    RAs, Decs : ndarray
        Oversampled sky meshes.
    RADec_to_i, RADec_to_j : SmoothBivariateSpline
        Sky-to-stamp interpolators.
    pixel_area_map : ndarray
        PAM stamp.
    tmp_bad_pix : ndarray
        Integer bad-pixel stamp.
    mjd : float
        Mid-exposure MJD, or 0 if headers are missing.
    pixel_sampled_RAs, pixel_sampled_Decs : ndarray
        Native-pixel sky meshes.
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

    print("Found xy", im, pix_xy)
    pix_xy = array(around(pix_xy), dtype=int32)

    subxs = arange(settings["padsize"], dtype=float64)/settings["oversample"]
    subys = arange(settings["padsize"], dtype=float64)/settings["oversample"]

    subxs -= median(arange(settings["patch"]*settings["oversample"], dtype=float64)/settings["oversample"])
    subys -= median(arange(settings["patch"]*settings["oversample"], dtype=float64)/settings["oversample"])

    subxs += pix_xy[0]
    subys += pix_xy[1]

    subxs, subys = meshgrid(subxs, subys)

    RAs, Decs =  w.all_pix2world(subxs, subys, 1)

    assert Decs.max() - Decs.min() > settings["splinepixelscale"]*(2*settings["splineradius"] + 1)*1.05, "Spline overfills patch!"

    subxs = arange(settings["patch"], dtype=float64)
    subys = arange(settings["patch"], dtype=float64)
    subxs -= median(subxs)
    subys -= median(subys)
    subxs += pix_xy[0]
    subys += pix_xy[1]
    subxs, subys = meshgrid(subxs, subys)
    pixel_sampled_RAs, pixel_sampled_Decs =  w.all_pix2world(subxs, subys, 1)

    pixel_sampled_js, pixel_sampled_is = meshgrid(arange(settings["patch"], dtype=float64), arange(settings["patch"], dtype=float64))

    RADec_to_i = SmoothBivariateSpline(x = reshape(pixel_sampled_RAs, settings["patch"]**2),
                                       y = reshape(pixel_sampled_Decs, settings["patch"]**2),
                                       z = reshape(pixel_sampled_is, settings["patch"]**2), kx = 1, ky = 1)
    RADec_to_j = SmoothBivariateSpline(x = reshape(pixel_sampled_RAs, settings["patch"]**2),
                                       y = reshape(pixel_sampled_Decs, settings["patch"]**2),
                                       z = reshape(pixel_sampled_js, settings["patch"]**2), kx = 1, ky = 1)

    tmp_bad_pix = zeros(f[exts[0]].data.shape, dtype=int32)
    for k in range(len(badx)):
        tmp_bad_pix[bady[k] - 1, badx[k] - 1] = 1

    pixelrange = [pix_xy[1] - patch2 - 1, pix_xy[1] + patch2, pix_xy[0] - patch2 - 1, pix_xy[0] + patch2]

    tmp_bad_pix = robust_index(tmp_bad_pix,
                               pixelrange[0], pixelrange[1], pixelrange[2], pixelrange[3])

    print(im,pixelrange[0], pixelrange[1], pixelrange[2], pixelrange[3])

    for ext in exts:
        data.append(robust_index(array(f[ext].data, dtype=float64),
                                 pixelrange[0], pixelrange[1], pixelrange[2], pixelrange[3]))


        for i in range(settings["patch"]):
            for j in range(settings["patch"]):
                radius = sqrt((i - patch2)**2 + (j - patch2)**2)
                if radius**2. >= (patch2 + 0.5)**2:
                    data[-1][i,j] = 0
                else:
                    if ext == exts[1]: #ERR
                        if settings["apodize"]:
                            data[-1][i,j] /= 1 - (radius/(patch2 + 0.5))**8.


    f.close()


    f = fits.open(pam)
    pixel_area_map = robust_index(array(f[1].data, dtype=float64),
                                  pixelrange[0], pixelrange[1], pixelrange[2], pixelrange[3],
                                  fill_value = 1.)
    f.close()

    return data, RAs, Decs, RADec_to_i, RADec_to_j, pixel_area_map, tmp_bad_pix, mjd, pixel_sampled_RAs, pixel_sampled_Decs, pixelrange


def get_data(settings, all_data, use_masked_dqs=False):
    """Read in the data.

    Parameters
    ----------
    settings : dict
        Fit settings with image paths and extension numbers.
    all_data : dict
        Data store to populate (stamps, invvars, RA/Dec).
    use_masked_dqs : bool, optional
        If True, also clear ``settings["maskdqs"]`` bits when
        building inverse-variance weights. Default is False.

    Returns
    -------
    all_data : dict
        The same dictionary after loading.
    """

    all_data["RADec_to_i"] = []
    all_data["RADec_to_j"] = []
    all_data["pixel_area_map"] = []
    all_data["mjd"] = []
    all_data["pixel_sampled_RAs"] = []
    all_data["pixel_sampled_Decs"] = []
    all_data["pixelranges"] = []

    for i in range(settings["n_img"]):
        print("Image ", i)
        data, RAs, Decs, RADec_to_i, RADec_to_j, pixel_area_map, tmp_bad_pix, mjd, pixel_sampled_RAs, pixel_sampled_Decs, pixelrange = read_image(im = settings["images"][i], pam = settings["pixel_area_map"][i], bad_pix_list = settings["bad_pixel_list"][i],
                                                                                                                                      exts = [settings[key][i] for key in ["sciext", "errext", "dqext"]], settings = settings, RA0 = settings["RA0"][i], Dec0 = settings["Dec0"][i])

        all_data["RADec_to_i"].append(RADec_to_i)
        all_data["RADec_to_j"].append(RADec_to_j)
        all_data["pixel_area_map"].append(pixel_area_map)
        all_data["mjd"].append(mjd)
        all_data["pixel_sampled_RAs"].append(pixel_sampled_RAs)
        all_data["pixel_sampled_Decs"].append(pixel_sampled_Decs)
        all_data["pixelranges"].append(pixelrange)

        DQ = array(data[2], uint8)

        if use_masked_dqs:
            print(settings["okaydqs"]+settings["maskdqs"])
            for okaydq in settings["okaydqs"]+settings["maskdqs"]:
                DQ = bitwise_and(DQ, ~ okaydq) # E.g., 111 with okaydq = 2: ~ okaydq = 101, so DQ -> 101. 101 with okaydq = 2: ~ okaydq = 101, so DQ -> 101
        else:
            for okaydq in settings["okaydqs"]:
                DQ = bitwise_and(DQ, ~ okaydq) # E.g., 111 with okaydq = 2: ~ okaydq = 101, so DQ -> 101. 101 with okaydq = 2: ~ okaydq = 101, so DQ -> 101
        DQ += tmp_bad_pix

        invvars = (data[1]*settings["errscale"][i])**-2. * (DQ == 0)

        bad_inds = where(isinf(invvars) + isnan(invvars) + isnan(data[0]))
        invvars[bad_inds] = 0.
        data[0][bad_inds] = 0.
        assert all(invvars >= 0)

        all_data["invvars"].append(invvars)

        all_data["RAs"].append(RAs)
        all_data["Decs"].append(Decs)
        all_data["scidata"].append(data[0])

    all_data["mjd"] = array(all_data["mjd"])

    return all_data


def get_PSFs(settings):
    """Read in the PSFs. Store FFTs. In the future, don't bother storing FFTs for point sources!!!

    Parameters
    ----------
    settings : dict
        Fit settings with ``psfs``, ``patch``, ``oversample``,
        ``psf_has_pix``, and ``base_dir``. Sets ``padsize``.

    Returns
    -------
    all_data : dict
        Data store with ``psf_FFTs`` and ``psf_subpixelized``.
    """
    all_data = dict(scidata = [], invvars = [], RAs = [], Decs = [])

    all_data["psf_FFTs"] = {}
    all_data["psf_subpixelized"] = {}

    basedir = settings["base_dir"]

    for psf in unique(settings["psfs"]):
        f = fits.open(psf)
        psfdata = array(f[0].data, dtype=float64)
        f.close()

        assert sum(psfdata == psfdata.max()) == 1, "PSF has multiple pixels at the same maximum!"

        print("psf shape ", psfdata.shape)
        model_shape = settings["patch"]*settings["oversample"]
        print("model shape ", model_shape)
        padsize = int(2**ceil(log2(max(max(psfdata.shape), model_shape))))
        print("padsize ", padsize)
        settings["padsize"] = padsize

        psfdata_pad = zeros([padsize]*2, dtype=float64)
        psfdata_pad[:psfdata.shape[0], :psfdata.shape[1]] = psfdata

        psfdata_odd = zeros([max(psfdata.shape) + (max(psfdata.shape) % 2 == 0)]*2, dtype=float64)
        padsize_odd = len(psfdata_odd)
        print("padsize_odd", padsize_odd)
        assert padsize_odd % 2 == 1

        psfdata_odd[:psfdata.shape[0], :psfdata.shape[1]] = psfdata

        if not settings["psf_has_pix"]:
            # Add the pixel convolution
            print("Adding pixel convolution!")

            pixel = zeros([padsize]*2, dtype=float64)
            pixel[:settings["oversample"], :settings["oversample"]] = 1.#/settings["oversample"]**2.
            #assert isclose(sum(pixel), 1.)

            psfdata_pad = array(real(ft.ifft2(ft.fft2(psfdata_pad) * ft.fft2(pixel))), dtype=float64)

            pixel = zeros([padsize_odd]*2, dtype=float64)
            pixel[:settings["oversample"], :settings["oversample"]] = 1.#/settings["oversample"]**2.
            psfdata_odd = array(real(ft.ifft2(ft.fft2(psfdata_odd) * ft.fft2(pixel))), dtype=float64)

        # Now, recenter
        maxinds = where(psfdata_pad == psfdata_pad.max())

        recenter = zeros([padsize]*2, dtype=float64)
        recenter[padsize - maxinds[0][0], padsize - maxinds[1][0]] = 1.

        psfdata_fft = ft.fft2(psfdata_pad) * ft.fft2(recenter)

        psf_test = ft.ifft2(psfdata_fft)
        assert abs(imag(psf_test)).max() < 1e-8

        psf_test = array(real(psf_test), dtype=float64)
        assert psf_test[0,0] == psf_test.max()

        all_data["psf_FFTs"][psf] = psfdata_fft

        maxinds = where(psfdata_odd == psfdata_odd.max())
        print("maxinds ", maxinds)
        recenter = zeros([padsize_odd]*2, dtype=float64)
        recenter[int(floor(psfdata.shape[0]/2.)) - maxinds[0][0], int(floor(psfdata.shape[1]/2.)) - maxinds[1][0]] = 1.

        psfdata = array(real(ft.ifft2(ft.fft2(psfdata_odd) * ft.fft2(recenter))), dtype=float64)

        all_data["psf_subpixelized"][psf] = psfdata

        save_img(all_data["psf_subpixelized"][psf], os.path.join(basedir, "psf_subpixelized.fits"))

    return all_data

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

    icoord = all_data["RADec_to_i"][i](parsed["pt_RA"][i], parsed["pt_Dec"][i])[0,0]
    jcoord = all_data["RADec_to_j"][i](parsed["pt_RA"][i], parsed["pt_Dec"][i])[0,0]

    j2d, i2d = meshgrid(arange(settings["patch"], dtype=float64)*settings["oversample"],
                        arange(settings["patch"], dtype=float64)*settings["oversample"])

    psfsize = len(all_data["psf_subpixelized"][settings["psfs"][i]])

    i2d -= icoord*settings["oversample"] - floor(psfsize/2.)
    j2d -= jcoord*settings["oversample"] - floor(psfsize/2.)


    i1d = reshape(i2d, settings["patch"]**2)
    j1d = reshape(j2d, settings["patch"]**2)
    coords = array([i1d, j1d])

    pixelized_psf = map_coordinates(all_data["psf_subpixelized"][settings["psfs"][i]], coordinates = coords, order = 2, mode="constant", cval = 0, prefilter = True)
    pixelized_psf = reshape(pixelized_psf, [settings["patch"], settings["patch"]])

    return pixelized_psf

def modelfn(parsed, im_ind = None, just_pt_flux = 0):#, all_data, settings):
    """Construct the model.

    Parameters
    ----------
    parsed : dict
        Named fit parameters.
    im_ind : list of int or None, optional
        Images to model. ``None`` uses every image.
    just_pt_flux : int, optional
        If nonzero, return only the point-source component.

    Returns
    -------
    models : ndarray
        Stack of ``(patch, patch)`` models.
    """

    if im_ind == None:
        im_ind = list(range(settings["n_img"]))

    models = pool.map(indiv_model, [(i, parsed, just_pt_flux) for i in im_ind])

    return array(models)

def indiv_model(args):
    """Build the galaxy+SN model for one image.

    Parameters
    ----------
    args : tuple
        ``(i, parsed, just_pt_flux)``.

    Returns
    -------
    convolved_model : ndarray
        ``(patch, patch)`` model including a sky pedestal
        unless ``just_pt_flux`` is set.
    """
    [i, parsed, just_pt_flux] = args

    if just_pt_flux:
        pixelized_psf = make_pixelized_PSF(parsed, i)
        if settings["epochs"][i] > 0:
            convolved_model = (pixelized_psf/all_data["pixel_area_map"][i])*(parsed["SN_ampl"][settings["epochs"][i] - 1])
        else:
            convolved_model = pixelized_psf*0.
        return convolved_model



    # map_coordinates numbers starting from 0, e.g., radius=3 => 0,1,2,(3),4,5,6
    xs = (all_data["RAs"][i] - (settings["RA0"][i] + parsed["dRA"][i]))*cos(settings["Dec0"][i]/(180./pi))/settings["splinepixelscale"] + settings["splineradius"]
    ys = (all_data["Decs"][i] - (settings["Dec0"][i] + parsed["dDec"][i]))/settings["splinepixelscale"] + settings["splineradius"]

    xs1D = reshape(xs, settings["padsize"]**2)
    ys1D = reshape(ys, settings["padsize"]**2)

    coords = array([xs1D, ys1D])

    subsampled_model = map_coordinates(parsed["coeffs"], coordinates = coords, order = 2, mode="constant", cval = 0, prefilter = True)
    subsampled_model = reshape(subsampled_model, [settings["padsize"], settings["padsize"]])

    subsampled_convolved_model = ft.ifft2(ft.fft2(subsampled_model) * all_data["psf_FFTs"][settings["psfs"][i]])
    subsampled_convolved_model = array(real(subsampled_convolved_model), dtype=float64)

    convolved_model = subsampled_convolved_model[settings["oversample2"]::settings["oversample"], settings["oversample2"]::settings["oversample"]]
    convolved_model = convolved_model[:settings["patch"], :settings["patch"]]

    if settings["epochs"][i] > 0:
        pixelized_psf = make_pixelized_PSF(parsed, i)
        convolved_model += (pixelized_psf/all_data["pixel_area_map"][i])*(parsed["SN_ampl"][settings["epochs"][i] - 1])


    if any(all_data["invvars"][i] != 0):
        sky_estimate = sum((all_data["scidata"][i] - convolved_model)*all_data["invvars"][i])/sum(all_data["invvars"][i])
    else:
        sky_estimate = 0.

    convolved_model += sky_estimate

    return convolved_model

def main(basedir=None):
    """Reload data with masked DQs and rewrite model/residual FITS.

    Parameters
    ----------
    basedir : str or None, optional
        Photometry run directory with ``fit_results.pickle`` and
        ``paramfile.txt``. ``None`` uses ``sys.argv[1]``.
    """
    if basedir is None:
        basedir = sys.argv[1]
    pkl_file = os.path.join(basedir, 'fit_results.pickle')
    pkl_data = gzip.open(pkl_file, 'rb')
    all_data, parsed, settings, SNCmat, Cmat = pickle.load(pkl_data)
    settings = read_paramfile(os.path.join(basedir, 'paramfile.txt'))
    settings = finish_settings(settings)
    print('Reloading data')
    all_data = get_PSFs(settings)
    all_data = get_data(settings, all_data, use_masked_dqs=True)
    basedir = settings['base_dir']
    settings['flux_scale'] = scoreatpercentile(all_data['scidata'], 99)
    print('settings["flux_scale"]', settings['flux_scale'])
    models = modelfn(parsed)
    save_img(models, os.path.join(basedir, 'models.fits'))
    save_img([(all_data['scidata'][i] - models[i]) * (all_data['invvars'][i] > 0)
              for i in range(settings['n_img'])],
             os.path.join(basedir, 'residuals.fits'))
    print('Done!')


if __name__ == '__main__':
    main()
