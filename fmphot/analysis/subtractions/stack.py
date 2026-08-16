#!/usr/bin/env python
"""Drizzle-stack per-epoch subtracted frames.

Mopex mosaic_covg segfaults on these large IRAC AORs. This builds the
science-minus-template mosaics from the per-frame residual stamps, adding
the fitted point-source model back so the transient remains in science epochs.
"""
import glob
import os
import sys

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from drizzle.drizzle import Drizzle


def _parse_paramfile(parfl):
    """Load a run config and remap epoch labels to integer indices.

    Parameters
    ----------
    parfl : str
        Path to ``fmphot.yaml`` or a legacy ``paramfile.txt``.

    Returns
    -------
    settings : dict
        Settings with ``images``, integer ``epochs``,
        ``epoch_names``, and integer ``patch``.
    """
    from fmphot.common.config import settings_from_file
    settings = settings_from_file(parfl)
    images = list(settings['images'])
    raw_epochs = list(settings['epochs'])
    epoch_names = [0]
    epoch_numbers = []
    for ep in raw_epochs:
        if ep not in epoch_names:
            epoch_names.append(ep)
        epoch_numbers.append(epoch_names.index(ep))
    settings['images'] = images
    settings['epochs'] = np.array(epoch_numbers)
    settings['epoch_names'] = epoch_names
    settings['patch'] = int(settings.get('patch', 35))
    return settings


def make_output_wcs(ra, dec, npix=751, pixscale=0.00016667):
    """Build a TAN WCS centered on the target.

    Parameters
    ----------
    ra : float
        Mosaic CRVAL1 in degrees.
    dec : float
        Mosaic CRVAL2 in degrees.
    npix : int, optional
        Output NAXIS1/NAXIS2. Default is 751.
    pixscale : float, optional
        Pixel scale in degrees. Default is 0.00016667 (~0.6 arcsec).

    Returns
    -------
    w : astropy.wcs.WCS
        Two-dimensional TAN WCS with ``pixel_shape`` set.
    """
    w = WCS(naxis=2)
    w.wcs.crval = [float(ra), float(dec)]
    w.wcs.crpix = [npix / 2.0 + 0.5, npix / 2.0 + 0.5]
    w.wcs.cdelt = [-float(pixscale), float(pixscale)]
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.pixel_shape = (int(npix), int(npix))
    return w


def _scalar(value):
    """Return the first element of an array-like as float.

    Parameters
    ----------
    value : float or array-like
        Scalar or sequence of RA/Dec values.

    Returns
    -------
    scalar : float
        ``value`` itself, or its first raveled element.
    """
    if isinstance(value, (list, tuple, np.ndarray)):
        return float(np.array(value).ravel()[0])
    return float(value)


IRAC_NATIVE_ARCSEC = 1.2


def _circular_stamp_mask(n):
    """Inscribed-circle mask for an ``n x n`` residual stamp.

    Parameters
    ----------
    n : int
        Stamp side length.

    Returns
    -------
    mask : ndarray of bool
        True inside ``r < n/2``.
    """
    n = int(n)
    center = 0.5 * (n - 1)
    yy, xx = np.ogrid[:n, :n]
    return (xx - center)**2 + (yy - center)**2 < (0.5 * n)**2


def _fit_radius_arcsec(patch, pixscale_arcsec=IRAC_NATIVE_ARCSEC):
    """On-sky radius of the photometry disk.

    Parameters
    ----------
    patch : int
        Odd stamp size in native pixels.
    pixscale_arcsec : float, optional
        Native pixel scale. Default is IRAC 1.2.

    Returns
    -------
    radius_arcsec : float
        ``(patch / 2) * pixscale``.
    """
    return 0.5 * float(patch) * float(pixscale_arcsec)


def _blank_mosaic_outside_radius(sci, wht, unc, outwcs, radius_arcsec):
    """Set mosaic pixels outside the fit disk to NaN / zero weight.

    Parameters
    ----------
    sci : ndarray
        Drizzled science image, modified in place.
    wht : ndarray
        Drizzle weights, modified in place.
    unc : ndarray
        Uncertainty image, modified in place.
    outwcs : astropy.wcs.WCS
        Mosaic WCS.
    radius_arcsec : float
        Keep pixels within this radius of the tangent point.

    Returns
    -------
    None
    """
    ny, nx = sci.shape
    crpix = np.array(outwcs.wcs.crpix, dtype=np.float64)
    cdelt = np.array(outwcs.wcs.cdelt, dtype=np.float64)
    yy, xx = np.indices((ny, nx), dtype=np.float64)
    # FITS crpix is 1-indexed
    dx = (xx + 1.0 - crpix[0]) * cdelt[0] * 3600.0
    dy = (yy + 1.0 - crpix[1]) * cdelt[1] * 3600.0
    outside = (dx**2 + dy**2) >= float(radius_arcsec)**2
    sci[outside] = np.nan
    unc[outside] = np.nan
    wht[outside] = 0.0


def _pixelrange(header, ra, dec, patch):
    """Native-pixel box around the target, matching photometry stamps.

    Parameters
    ----------
    header : astropy.io.fits.Header
        WCS header of the original CBCD.
    ra : float
        Target RA in degrees.
    dec : float
        Target Dec in degrees.
    patch : int
        Odd stamp size in native pixels.

    Returns
    -------
    pixelrange : list of int
        ``[i0, i1, j0, j1]`` slice bounds (row then column).
    """
    w = WCS(header)
    pix_xy = np.array(np.around(w.all_world2pix([[float(ra), float(dec)]], 1)[0]),
                      dtype=np.int32)
    patch2 = int(np.floor(patch / 2.0))
    return [int(pix_xy[1] - patch2 - 1), int(pix_xy[1] + patch2),
            int(pix_xy[0] - patch2 - 1), int(pix_xy[0] + patch2)]


def _stamp_slices(data_shape, stamp_shape, pixelrange):
    """Destination/source slices that paste a stamp, centering if sizes differ.

    Parameters
    ----------
    data_shape : tuple of int
        ``(ny, nx)`` of the destination frame.
    stamp_shape : tuple of int
        ``(ny, nx)`` of the residual stamp.
    pixelrange : sequence of int
        ``[i0, i1, j0, j1]`` intended paste box.

    Returns
    -------
    slices : tuple of slice or None
        ``(dst_i, dst_j, src_i, src_j)``, or ``None`` if the
        clipped box is empty.
    """
    i0, i1, j0, j1 = [int(v) for v in pixelrange]
    ny, nx = [int(v) for v in stamp_shape]
    di = i1 - i0
    dj = j1 - j0
    if (di, dj) != (ny, nx):
        i0 = i0 + (di - ny) // 2
        j0 = j0 + (dj - nx) // 2
        i1 = i0 + ny
        j1 = j0 + nx
    src_i0 = 0
    src_j0 = 0
    dst_i0, dst_i1 = i0, i1
    dst_j0, dst_j1 = j0, j1
    if dst_i0 < 0:
        src_i0 = -dst_i0
        dst_i0 = 0
    if dst_j0 < 0:
        src_j0 = -dst_j0
        dst_j0 = 0
    if dst_i1 > data_shape[0]:
        dst_i1 = data_shape[0]
    if dst_j1 > data_shape[1]:
        dst_j1 = data_shape[1]
    src_i1 = src_i0 + (dst_i1 - dst_i0)
    src_j1 = src_j0 + (dst_j1 - dst_j0)
    if dst_i1 <= dst_i0 or dst_j1 <= dst_j0:
        return None
    return (slice(dst_i0, dst_i1), slice(dst_j0, dst_j1),
            slice(src_i0, src_i1), slice(src_j0, src_j1))


def _add_stamp(data, stamp, pixelrange):
    """Paste a stamp into ``data`` at ``pixelrange``.

    Parameters
    ----------
    data : ndarray
        Destination image, modified in place.
    stamp : ndarray
        Residual (or residual plus point-source) stamp.
    pixelrange : sequence of int
        ``[i0, i1, j0, j1]`` paste box.

    Returns
    -------
    data : ndarray
        The same array passed in.
    """
    slices = _stamp_slices(data.shape, stamp.shape, pixelrange)
    if slices is None:
        return data
    dst_i, dst_j, src_i, src_j = slices
    data[dst_i, dst_j] = stamp[src_i, src_j]
    return data


def _prepare_frame(subfile, origfile, stamp, ra, dec, patch):
    """Build a residual-only frame: zeros outside the fitted disk.

    Pasting residuals onto the raw CBCD left unsubtracted galaxy light
    outside the stamp. Square-stamp corners are also unmodeled (the
    galaxy spline is circular), so they are masked before drizzle.

    Parameters
    ----------
    subfile : str
        Unused subtracted-frame path (kept for the caller’s dict).
    origfile : str
        Original CBCD used for WCS, shape, uncertainty, and mask.
    stamp : array-like
        Residual stamp to paste (science epochs should already
        include the point-source model).
    ra : float
        Target RA in degrees.
    dec : float
        Target Dec in degrees.
    patch : int
        Requested stamp size; overwritten by ``stamp.shape[0]``.

    Returns
    -------
    data : ndarray
        Residual-only frame, zeros outside the stamp.
    inwcs : astropy.wcs.WCS
        WCS of the original CBCD.
    weight : ndarray
        Inverse-variance weights (mask and uncertainty applied).
    header : astropy.io.fits.Header
        Header of the original CBCD.
    """
    hdu = fits.open(origfile, memmap=False)
    header = hdu[0].header
    shape = hdu[0].data.shape
    hdu.close()

    stamp = np.array(stamp, dtype=np.float32)
    patch = int(stamp.shape[0])
    inside = _circular_stamp_mask(patch)
    stamp = stamp.copy()
    stamp[~inside] = 0.0
    data = np.zeros(shape, dtype=np.float32)
    pixelrange = _pixelrange(header, ra, dec, patch)
    data = _add_stamp(data, stamp, pixelrange)
    data = np.where(np.isfinite(data), data, 0.0).astype(np.float32)

    stamp_mask = np.zeros(shape, dtype=bool)
    slices = _stamp_slices(shape, stamp.shape, pixelrange)
    if slices is not None:
        dst_i, dst_j, src_i, src_j = slices
        circ = inside[src_i, src_j]
        stamp_mask[dst_i, dst_j] = circ

    weight = np.zeros(shape, dtype=np.float32)
    uncfile = origfile.replace('cbcd.fits', 'cbunc.fits')
    if os.path.exists(uncfile):
        uhdu = fits.open(uncfile, memmap=False)
        unc = np.array(uhdu[0].data, dtype=np.float32)
        uhdu.close()
        good = stamp_mask & np.isfinite(unc) & (unc > 0) & np.isfinite(data)
        weight[good] = 1.0 / np.square(unc[good])
    else:
        weight[stamp_mask] = 1.0

    maskfile = origfile.replace('cbcd.fits', 'bimsk.fits')
    if os.path.exists(maskfile):
        mhdu = fits.open(maskfile, memmap=False)
        mask = np.array(mhdu[0].data)
        mhdu.close()
        weight[mask != 0] = 0.0

    inwcs = WCS(header)
    return data, inwcs, weight, header


def stack_files(file_info, ra, dec, outfile, patch=35, npix=751,
                pixscale=0.00016667):
    """Drizzle residual stamps onto a common TAN mosaic.

    Parameters
    ----------
    file_info : list of dict
        Each dict has ``subfile``, ``origfile``, and ``stamp``.
    ra : float
        Mosaic center RA in degrees.
    dec : float
        Mosaic center Dec in degrees.
    outfile : str
        Destination FITS path (SCI/WHT/ERR HDUs).
    patch : int, optional
        Photometry stamp size in native pixels. Default is 35.
    npix : int, optional
        Output mosaic size. Default is 751.
    pixscale : float, optional
        Output pixel scale in degrees. Default is 0.00016667.

    Returns
    -------
    outfile : str
        The same path written to disk.
    """
    outwcs = make_output_wcs(ra, dec, npix=npix, pixscale=pixscale)
    driz = Drizzle(outwcs=outwcs, wt_scl='', pixfrac=1.0, kernel='square',
                   fillval='INDEF')

    n_used = 0
    header0 = None
    for i, info in enumerate(file_info):
        data, inwcs, weight, header = _prepare_frame(
            info['subfile'], info['origfile'], info['stamp'], ra, dec, patch)
        if header0 is None:
            header0 = header
        if np.any(weight > 0):
            driz.add_image(data, inwcs, inwht=weight, expin=1.0,
                           in_units='cps', wt_scl=1.0)
            n_used += 1
        if (i + 1) % 50 == 0 or (i + 1) == len(file_info):
            print('  stacked {0}/{1} frames ({2} used)'.format(
                i + 1, len(file_info), n_used))

    sci = np.array(driz.outsci, dtype=np.float32)
    wht = np.array(driz.outwht, dtype=np.float32)
    sci[wht <= 0] = np.nan
    unc = np.full(sci.shape, np.nan, dtype=np.float32)
    good = wht > 0
    unc[good] = 1.0 / np.sqrt(wht[good])
    _blank_mosaic_outside_radius(
        sci, wht, unc, outwcs, _fit_radius_arcsec(patch))

    hdr = outwcs.to_header()
    if header0 is not None:
        for key in ('OBJECT', 'CHNLNUM', 'MJD_OBS', 'MJD', 'DATE_OBS',
                    'EXPTIME', 'AORKEY', 'TELESCOP', 'INSTRUME'):
            if key in header0:
                hdr[key] = header0[key]
    hdr['NSTACK'] = n_used
    hdr['BUNIT'] = 'MJy/sr'
    hdr['FITRAD'] = (_fit_radius_arcsec(patch), '[arcsec] photometry disk; outside is blank')
    hdr['COMMENT'] = 'Drizzle stack of forward-model subtracted frames'
    hdr['COMMENT'] = 'Pixels outside FITRAD are NaN (unmodeled stamp corners)'

    hdul = fits.HDUList([
        fits.PrimaryHDU(sci, header=hdr),
        fits.ImageHDU(wht, name='WHT'),
        fits.ImageHDU(unc, name='ERR'),
    ])
    hdul.writeto(outfile, overwrite=True, output_verify='silentfix')
    print('Wrote {0} ({1} frames)'.format(outfile, n_used))
    return outfile


def _epoch_output_name(basedir, objname, channel, files, epoch):
    """Build the stacked-difference filename for one epoch.

    Parameters
    ----------
    basedir : str
        Directory that receives the mosaic.
    objname : str
        Object name prefix.
    channel : str
        IRAC channel, ``ch1`` or ``ch2``.
    files : list of str
        Original CBCD paths; the first supplies MJD and AORKEY.
    epoch : int
        Integer epoch index. ``0`` uses the date string
        ``template``.

    Returns
    -------
    outfile : str
        Full path of the form
        ``{objname}.{channel}.{datestr}.{aorkey}_stk.diff.fits``.
    """
    first = files[0]
    hdu = fits.open(first)
    mjd = hdu[0].header['MJD_OBS']
    aorkey = str(hdu[0].header.get('AORKEY', 'stack'))
    hdu.close()
    datestr = Time(mjd, format='mjd').datetime.strftime('ut%y%m%d')
    if int(epoch) == 0:
        datestr = 'template'
    return os.path.join(basedir,
        '{0}.{1}.{2}.{3}_stk.diff.fits'.format(
            objname, channel, datestr, aorkey))


def stack_all_epochs(basedir, ra=None, dec=None, objname=None, channel='ch2',
                     paramfile=None, science_only=True):
    """Drizzle-stack residual stamps for every selected epoch.

    Science epochs add the fitted point-source model back so the
    transient remains in the difference mosaic.

    Parameters
    ----------
    basedir : str
        Photometry run directory with ``residuals.fits`` and a
        run config.
    ra : float or None, optional
        Mosaic center RA in degrees. ``None`` uses ``RA0`` from
        the run config.
    dec : float or None, optional
        Mosaic center Dec in degrees. ``None`` uses ``Dec0``.
    objname : str or None, optional
        Object name in output filenames. ``None`` defaults to
        ``AT2017gfo``.
    channel : str, optional
        IRAC channel used to locate original CBCDs. Default is
        ``'ch2'``.
    paramfile : str or None, optional
        Run-config path. ``None`` calls ``find_run_config(basedir)``.
    science_only : bool, optional
        If True, skip template epoch 0. Default is True.

    Returns
    -------
    outfiles : list of str
        Paths of the written ``_stk.diff.fits`` mosaics.

    Raises
    ------
    ValueError
        If ``residuals.fits`` spatial size does not match the
        configured ``patch``.
    """
    if paramfile is None:
        from fmphot.common.config import find_run_config
        paramfile = find_run_config(basedir)
    settings = _parse_paramfile(paramfile)

    if ra is None:
        ra = _scalar(settings['RA0'])
    if dec is None:
        dec = _scalar(settings['Dec0'])
    if objname is None:
        objname = 'AT2017gfo'
    patch = int(settings.get('patch', 35))

    residuals = fits.getdata(os.path.join(basedir, 'residuals.fits'))
    resid_patch = int(residuals.shape[-1])
    if patch and resid_patch != patch:
        raise ValueError(
            'residuals.fits is {0} but paramfile patch is {1}. '
            'Photometry did not finish for this stamp size; not '
            'stacking stale residuals.'.format(residuals.shape, patch))
    patch = resid_patch
    pt_file = os.path.join(basedir, 'pt_models.fits')
    if os.path.exists(pt_file):
        pt_models = fits.getdata(pt_file)
    else:
        pt_models = np.zeros_like(residuals)

    images = list(settings['images'])
    epochs = np.array(settings['epochs'])
    outfiles = []

    for ee in sorted(set(epochs.tolist())):
        if science_only and int(ee) == 0:
            continue
        inds = np.where(epochs == ee)[0]
        print('Stacking epoch {0} ({1} images)'.format(ee, len(inds)))
        file_info = []
        orig_files = []
        for imind in inds:
            merged = images[imind]
            orig = merged.replace('cbcd_merged.fits', 'cbcd.fits')
            orig = orig.replace(os.sep + 'subtraction' + os.sep,
                                os.sep + channel + os.sep)
            sub = os.path.join(basedir,
                'sub_stack_epoch{0}'.format(str(int(ee)).zfill(3)),
                'ims',
                os.path.basename(merged).replace('cbcd_merged.fits',
                    'cbcd_sub.fits'))
            stamp = np.array(residuals[imind], dtype=np.float64)
            if int(ee) > 0:
                stamp = stamp + np.array(pt_models[imind], dtype=np.float64)
            file_info.append({
                'subfile': sub,
                'origfile': orig,
                'stamp': stamp,
            })
            orig_files.append(orig)

        outfile = _epoch_output_name(basedir, objname, channel, orig_files, ee)
        stack_files(file_info, ra, dec, outfile, patch=patch)
        outfiles.append(outfile)

    return outfiles


if __name__ == '__main__':
    basedir = sys.argv[1] if len(sys.argv) > 1 else \
        '/data/ckilpatrick/spitzer/2017gfo/ch2'
    ra = float(sys.argv[2]) if len(sys.argv) > 2 else 197.45035416666664
    dec = float(sys.argv[3]) if len(sys.argv) > 3 else -23.381484166666667
    objname = sys.argv[4] if len(sys.argv) > 4 else 'AT2017gfo'
    channel = sys.argv[5] if len(sys.argv) > 5 else 'ch2'
    stack_all_epochs(basedir, ra, dec, objname, channel)
