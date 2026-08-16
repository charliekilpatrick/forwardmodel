"""Mopex mosaicking of IRAC (and NIRCam-style) epoch directories.

Builds science stacks from per-epoch CBCD frames: filter on-target
exposures, run Mopex, then sanitize, photometrically rescale, and
optionally copy products into a photpipe tree.
"""
import os
import glob
import multiprocessing as mp
import shutil
import copy
import time
import astropy
import numpy as np
from astropy.io import fits
from astropy import wcs
from astropy.time import Time

from fmphot.common.frames import target_on_chip


def format_header(img):
    """Write MJD, gain, obstype, and IRAC saturation keywords.

    Parameters
    ----------
    img : str
        Path to a stacked FITS image (``stk``, noise, mask, or coverage).
    """

    hdu = fits.open(img)
    hdr = hdu[0].header

    hdu[0].header['MJD-OBS'] = Time(hdr['DATE_OBS']).mjd 
    hdu[0].header['GAIN'] = 1.0
    hdu[0].header['RDNOISE'] = 0.0

    if 'stk.fits' in img:
        hdu[0].header['OBSTYPE']='OBJECT'
    elif 'stk.noise.fits' in img:
        hdu[0].header['OBSTYPE']='NOISE'
    elif 'stk.mask.fits' in img:
        hdu[0].header['OBSTYPE']='MASK'
    elif 'stk.cov.fits' in img:
        hdu[0].header['OBSTYPE']='COVERAGE'

    if 'ch1' in img:
        #https://irsa.ipac.caltech.edu/data/SPITZER/docs/irac/iracinstrumenthandbook/9/
        # Assume 2.8 mJy saturation level
        hdu[0].header['SATURATE']=330.905902179
    elif 'ch2' in img:
        hdu[0].header['SATURATE']=342.723970114
    elif 'ch3' in img:
        hdu[0].header['SATURATE']=3190.87834245
    elif 'ch4' in img:
        hdu[0].header['SATURATE']=3427.23970114

    hdu.writeto(img, overwrite=True, output_verify='silentfix')

def rescale_img(img, target_zpt=27.5, zpt_err=0.01):
    """Rescale a mosaic from MJy/sr to a target AB zeropoint.

    Parameters
    ----------
    img : str
        Path to the FITS image to rescale in place.
    target_zpt : float, optional
        Destination AB magnitude zeropoint. Default is 27.5.
    zpt_err : float, optional
        Conservative zeropoint uncertainty written to ``ZPTMUNC``.
        Default is 0.01 mag.
    """

    hdu = fits.open(img)
    hdr = hdu[0].header

    if 'stk.fits' in img:
        hdu[0].data = hdu[0].data - np.min(hdu[0].data)


    w = wcs.WCS(hdr)

    pscale = np.mean(wcs.utils.proj_plane_pixel_scales(w)) * 3600.0

    zpt=-2.5*np.log10(pscale*pscale*23.5045*1.0e-6/3631.0)

    rescale = 10**(0.4*(target_zpt - zpt))

    hdu[0].header['ZPTMAG']=target_zpt

    # Conservatively estimate 1% uncertainty:
    # https://irsa.ipac.caltech.edu/data/SPITZER/docs/irac/iracinstrumenthandbook/52/
    hdu[0].header['ZPTMUNC']=zpt_err

    hdu[0].data = hdu[0].data * rescale
    # Rescale saturate
    hdu[0].header['SATURATE']=hdr['SATURATE']*rescale

    hdu.writeto(img, overwrite=True, output_verify='silentfix')


def sanitize_and_create_mask(img):
    """Zero NaN pixels and write a companion ``.mask.fits`` file.

    Parameters
    ----------
    img : str
        Path to the science mosaic. NaNs are set to 0 and a uint16
        mask (129 at former NaNs) is written beside it.
    """

    hdu = fits.open(img)
    data = hdu[0].data

    # Get parts of image that are nan
    mask = np.isnan(data)

    # Set pixels to 129 in mask for nan values
    newdata = np.zeros(data.shape)
    newdata[mask]=129

    # Reset image to 0 where it was previously masked to nan
    hdu[0].data[mask] = 0

    newdata = newdata.astype('uint16')
    newhdu = fits.PrimaryHDU()

    newhdu.data = newdata
    newhdu.header = hdu[0].header
    newhdu.header['BITPIX']=16

    maskfile = img.replace('.fits','.mask.fits')

    newhdu.writeto(maskfile, overwrite=True, output_verify='silentfix')
    hdu.writeto(img, overwrite=True, output_verify='silentfix')


def create_fif(ra, dec, imsize=750, pixscale=0.000166670,
    filename='mosaic_fif.tbl'):
    """Write a Mopex fiducial-image-frame (FIF) table.

    Parameters
    ----------
    ra : float
        Mosaic CRVAL1 in degrees.
    dec : float
        Mosaic CRVAL2 in degrees.
    imsize : int, optional
        Output NAXIS1/NAXIS2 in pixels. Default is 750.
    pixscale : float, optional
        Pixel scale in degrees. Default is 0.000166670 (~0.6 arcsec).
    filename : str, optional
        Destination FIF table path. Default is ``mosaic_fif.tbl``.
    """

    crpix = float(imsize)/2.0 + 0.5

    with open(filename, 'w') as outfile:
        outfile.write('\\char comment = Custom FIF by CDK \n')
        outfile.write('\\char Date-Time = '+time.asctime()+'\n')
        outfile.write('\\char PROJTYPE = \'TAN\' \n')
        outfile.write(f'\\real  CRVAL1 = {ra} \n')
        outfile.write(f'\\real  CRVAL2 = {dec} \n')
        outfile.write(f'\\real  CRPIX1 = {crpix} \n')
        outfile.write(f'\\real  CRPIX2 = {crpix} \n')
        outfile.write(f'\\real  CROTA2 = 0.0 \n')
        outfile.write(f'\\int   NAXIS1 = {imsize} \n')
        outfile.write(f'\\int   NAXIS2 = {imsize} \n')
        outfile.write(f'\\real  CDELT1 = -{pixscale} \n')
        outfile.write(f'\\real  CDELT2 =  {pixscale} \n')
        outfile.write(f'\\char  CTYPE1 =  \"RA---TAN\" \n')
        outfile.write(f'\\char  CTYPE2 =  \"DEC--TAN\" \n')

def filter0(list_of_fls):
    """Drop IRAC calibration frames whose names contain ``_0000_0000_``.

    Parameters
    ----------
    list_of_fls : list of str
        Candidate FITS paths.

    Returns
    -------
    filtered : list of str
        Paths that are not calibration ``_0000_0000_`` frames.
    """
    return [item for item in list_of_fls if item.count('_0000_0000_') == 0]

def write_out_inlist(fls, outfile):
    """Write one path per line to a Mopex input list.

    Parameters
    ----------
    fls : list of str
        File paths to list.
    outfile : str
        Destination list file.
    """
    with open(outfile, 'w') as f:
        f.write('\n'.join(fls)+'\n')

def run_dir_irac(var):
    """Mosaic one IRAC epoch directory with Mopex.

    Parameters
    ----------
    var : tuple
        Packed worker arguments ``(dr, mopex, ra, dec, channel,
        min_exptime, min_mjd, max_mjd, objname, use_fif, one_epoch,
        basedir, photpipe)``. All values are strings except ``dr``
        (epoch directory path). ``photpipe`` may be ``'None'``.
    """
    dr, mopex, ra, dec, channel, min_exptime,\
        min_mjd, max_mjd, objname, use_fif, one_epoch, basedir, photpipe = var

    ra = float(ra) ; dec = float(dec) ; min_exptime = float(min_exptime)
    min_mjd = float(min_mjd) ; max_mjd = float(max_mjd)

    use_fif = str(use_fif)=='True'
    one_epoch = str(one_epoch)=='True'

    if photpipe=='None':
        photpipe = None

    wd = os.path.abspath(os.path.join(dr, channel))

    if not os.path.exists(wd):
        os.makedirs(wd)

    # Delete leftover mopex work files, but keep science frames and Rmask
    keep_suffixes = ('cbcd.fits', 'cbunc.fits', 'bimsk.fits')
    keep_dirs = ('Rmask', 'input')
    for file in glob.glob(os.path.join(dr, channel, '*')):
        if any(file.endswith(suf) for suf in keep_suffixes):
            continue
        if os.path.isdir(file) and os.path.basename(file) in keep_dirs:
            continue
        if os.path.isdir(file):
            shutil.rmtree(file)
        else:
            os.remove(file)

    fls = filter0(glob.glob(os.path.join(dr, channel, '*cbcd.fits')))
    fls.sort()

    new_fls = []
    for fl in fls:
        hdu = fits.open(fl, mode='readonly')
        mjd = hdu[0].header['MJD_OBS']

        if mjd < min_mjd or mjd > max_mjd:
            print(f'Skipping {fl}: outside MJD {min_mjd}->{max_mjd}')
            continue

        if min_exptime:
            exptime=hdu[0].header['EXPTIME']
            if exptime<min_exptime:
                print(f'Skipping {fl}: EXPTIME={exptime}<{min_exptime}')
                continue

        if not target_on_chip(hdu[0].header, ra, dec):
            print(f'Skipping {fl}: ra={ra}, dec={dec} not in image')
            continue

        new_fls.append(fl)

    fls = copy.copy(new_fls)
    nfls = len(fls)

    print(f'We need to reduce {nfls} files for {dr}')

    if nfls==0:
        print(f'WARNING: no files to reduce.  Skipping reduction of {dr}')
        return

    first_file = fls[0]
    mjd = fits.open(first_file)[0].header['MJD_OBS']
    aorkey = str(fits.open(first_file)[0].header['AORKEY'])
    t = Time(mjd, format='mjd')

    if one_epoch:
        datestr = 'all'
    else:
        datestr = t.datetime.strftime('ut%y%m%d')

    baseoutname = f'{objname}.{channel}.{datestr}.{aorkey}_stk.fits'
    baseoutcov = baseoutname.replace('.fits','.cov.fits')
    baseoutunc = baseoutname.replace('.fits','.noise.fits')
    baseoutmsk = baseoutname.replace('.fits','.mask.fits')

    ufls = [fl.replace("cbcd.fits", "cbunc.fits") for fl in fls]
    mfls = [fl.replace("cbcd.fits", "bimsk.fits") for fl in fls]

    if not os.path.exists(os.path.join(wd, 'input')):
        os.makedirs(os.path.join(wd, 'input'))

    write_out_inlist(fls, os.path.join(wd,  'input/images.list'))
    write_out_inlist(ufls, os.path.join(wd, 'input/sigma.list'))
    write_out_inlist(mfls, os.path.join(wd, 'input/mask.list'))

    from fmphot.common import io as fmio
    fmio.copy_mopex_support(mopex, wd)

    inp = f'-I input/images.list -S input/sigma.list -d input/mask.list -O {wd}'

    if use_fif:
        fif_file = os.path.join(wd, 'mosaic_fif.tbl')
        create_fif(ra, dec, imsize=750, pixscale=0.000166670,
            filename=fif_file)
        inp += f' -F {fif_file}'

    print('Running mopex in {0}'.format(wd))
    fmio.run_mopex(wd, channel, inp, use_fif=use_fif)
    fmio.cleanup_mopex_work(wd)
    fmio.promote_mosaics(
        wd,
        os.path.join(basedir, baseoutname),
        os.path.join(basedir, baseoutcov),
        os.path.join(basedir, baseoutunc))

    outimg = f'{basedir}/{baseoutname}'
    if os.path.exists(outimg):
        sanitize_and_create_mask(outimg)

    for file in [f'{basedir}/{baseoutname}',f'{basedir}/{baseoutunc}',
        f'{basedir}/{baseoutcov}',f'{basedir}/{baseoutmsk}']:
        if os.path.exists(file):
            format_header(file)

    for file in [f'{basedir}/{baseoutname}',f'{basedir}/{baseoutunc}']:
        if os.path.exists(file):
            rescale_img(file)

    if photpipe:
        rawdir = os.path.join(photpipe, 'rawdata', objname, channel)
        if not os.path.exists(rawdir):
            os.makedirs(rawdir)

        outbaseimg = os.path.join(rawdir, baseoutname)
        shutil.copyfile(f'{basedir}/{baseoutname}', outbaseimg)

        workdir = os.path.join(photpipe, 'workspace', objname, channel)
        if not os.path.exists(workdir):
            os.makedirs(workdir)

        outbaseunc = os.path.join(workdir, baseoutunc)
        if os.path.exists(f'{basedir}/{baseoutunc}'):
            shutil.copyfile(f'{basedir}/{baseoutunc}', outbaseunc)

        outbasemsk = os.path.join(workdir, baseoutmsk)
        if os.path.exists(f'{basedir}/{baseoutmsk}'):
            shutil.copyfile(f'{basedir}/{baseoutmsk}', outbasemsk)

def run_dir_nircam(var):
    """Mosaic one NIRCam-style epoch directory with Mopex.

    Parameters
    ----------
    var : tuple
        Packed worker arguments ``(dr, mopex, ra, dec, channel,
        min_exptime, min_mjd, max_mjd, objname, use_fif, one_epoch,
        basedir, photpipe)``. Same layout as ``run_dir_irac``.
    """
    dr, mopex, ra, dec, channel, min_exptime,\
        min_mjd, max_mjd, objname, use_fif, one_epoch, basedir, photpipe = var

    ra = float(ra) ; dec = float(dec) ; min_exptime = float(min_exptime)
    min_mjd = float(min_mjd) ; max_mjd = float(max_mjd)

    use_fif = str(use_fif)=='True'
    one_epoch = str(one_epoch)=='True'

    if photpipe=='None':
        photpipe = None

    wd = os.path.abspath(os.path.join(dr, channel))

    if not os.path.exists(wd):
        os.makedirs(wd)

    fls = filter0(glob.glob(os.path.join(dr, channel, '*cbcd.fits')))
    fls.sort()

    new_fls = []
    for fl in fls:
        hdu = fits.open(fl, mode='readonly')
        mjd = hdu[0].header['MJD_OBS']

        if mjd < min_mjd or mjd > max_mjd:
            print(f'Skipping {fl}: outside MJD {min_mjd}->{max_mjd}')
            continue

        if min_exptime:
            exptime=hdu[0].header['EXPTIME']
            if exptime<min_exptime:
                print(f'Skipping {fl}: EXPTIME={exptime}<{min_exptime}')
                continue

        if not target_on_chip(hdu[0].header, ra, dec):
            print(f'Skipping {fl}: ra={ra}, dec={dec} not in image')
            continue

        new_fls.append(fl)

    fls = copy.copy(new_fls)
    nfls = len(fls)

    print(f'We need to reduce {nfls} files for {dr}')

    if nfls==0:
        print(f'WARNING: no files to reduce.  Skipping reduction of {dr}')
        return

    first_file = fls[0]
    mjd = fits.open(first_file)[0].header['MJD_OBS']
    aorkey = str(fits.open(first_file)[0].header['AORKEY'])
    t = Time(mjd, format='mjd')

    if one_epoch:
        datestr = 'all'
    else:
        datestr = t.datetime.strftime('ut%y%m%d')

    baseoutname = f'{objname}.{channel}.{datestr}.{aorkey}_stk.fits'
    baseoutcov = baseoutname.replace('.fits','.cov.fits')
    baseoutunc = baseoutname.replace('.fits','.noise.fits')
    baseoutmsk = baseoutname.replace('.fits','.mask.fits')

    ufls = [fl.replace("cbcd.fits", "cbunc.fits") for fl in fls]
    mfls = [fl.replace("cbcd.fits", "bimsk.fits") for fl in fls]

    if not os.path.exists(os.path.join(wd, 'input')):
        os.makedirs(os.path.join(wd, 'input'))

    write_out_inlist(fls, os.path.join(wd,  'input/images.list'))
    write_out_inlist(ufls, os.path.join(wd, 'input/sigma.list'))
    write_out_inlist(mfls, os.path.join(wd, 'input/mask.list'))

    from fmphot.common import io as fmio
    fmio.copy_mopex_support(mopex, wd)

    inp = f'-I input/images.list -S input/sigma.list -d input/mask.list -O {wd}'

    if use_fif:
        fif_file = os.path.join(wd, 'mosaic_fif.tbl')
        create_fif(ra, dec, imsize=750, pixscale=0.000166670,
            filename=fif_file)
        inp += f' -F {fif_file}'

    print('Running mopex in {0}'.format(wd))
    fmio.run_mopex(wd, channel, inp, use_fif=use_fif)
    fmio.cleanup_mopex_work(wd)
    fmio.promote_mosaics(
        wd,
        os.path.join(basedir, baseoutname),
        os.path.join(basedir, baseoutcov),
        os.path.join(basedir, baseoutunc))

    outimg = f'{basedir}/{baseoutname}'
    if os.path.exists(outimg):
        sanitize_and_create_mask(outimg)

    for file in [f'{basedir}/{baseoutname}',f'{basedir}/{baseoutunc}',
        f'{basedir}/{baseoutcov}',f'{basedir}/{baseoutmsk}']:
        if os.path.exists(file):
            format_header(file)

    for file in [f'{basedir}/{baseoutname}',f'{basedir}/{baseoutunc}']:
        if os.path.exists(file):
            rescale_img(file)

    if photpipe:
        rawdir = os.path.join(photpipe, 'rawdata', objname, channel)
        if not os.path.exists(rawdir):
            os.makedirs(rawdir)

        outbaseimg = os.path.join(rawdir, baseoutname)
        shutil.copyfile(f'{basedir}/{baseoutname}', outbaseimg)

        workdir = os.path.join(photpipe, 'workspace', objname, channel)
        if not os.path.exists(workdir):
            os.makedirs(workdir)

        outbaseunc = os.path.join(workdir, baseoutunc)
        if os.path.exists(f'{basedir}/{baseoutunc}'):
            shutil.copyfile(f'{basedir}/{baseoutunc}', outbaseunc)

        outbasemsk = os.path.join(workdir, baseoutmsk)
        if os.path.exists(f'{basedir}/{baseoutmsk}'):
            shutil.copyfile(f'{basedir}/{baseoutmsk}', outbasemsk)

def initial_process(basedir, mopex, ra, dec, objname, channel='ch1',
    min_exptime=None, date_range=[], nprocesses=8, use_fif=False,
    one_epoch=False, photpipe=None, instrument='irac', include_epochs=None):
    """Mosaic every selected epoch directory in parallel.

    Parameters
    ----------
    basedir : str
        Object/channel root that contains ``utYYMMDD`` epoch folders.
    mopex : str
        Path to the Mopex installation (cal/cdf and env scripts).
    ra : float
        Target right ascension in degrees; frames that miss this
        position are skipped.
    dec : float
        Target declination in degrees.
    objname : str
        Object name used in output mosaic filenames.
    channel : str, optional
        IRAC or NIRCam band subdirectory (``ch1``, ``ch2``, ``F200W``,
        …). Default is ``'ch1'``.
    min_exptime : float or None, optional
        Drop frames shorter than this exposure time in seconds.
        ``None`` keeps all exposures.
    date_range : list, optional
        Optional ``[min_mjd, max_mjd]`` window. An empty list keeps
        all dates.
    nprocesses : int, optional
        Size of the multiprocessing pool. Default is 8.
    use_fif : bool, optional
        If True, write a custom FIF so all mosaics share a WCS.
        Default is False.
    one_epoch : bool, optional
        If True, name outputs with date string ``all`` instead of
        ``utYYMMDD``. Default is False.
    photpipe : str or None, optional
        If set, copy mosaics into this photpipe tree under
        ``rawdata`` / ``workspace``.
    instrument : str, optional
        ``'irac'`` runs ``run_dir_irac``; any other value currently
        does not map workers. Default is ``'irac'``.
    include_epochs : list or None, optional
        Epoch directory names to keep. ``None`` uses every UT folder.
    """

    pool = mp.Pool(processes=nprocesses)

    from fmphot.common import options
    drs = options.filter_ut_dirs(basedir, include_epochs)
    if len(date_range)==2:
        min_mjd = date_range[0]
        max_mjd = date_range[1]
    else:
        min_mjd = -999999
        max_mjd = 999999
    var = [(dr, mopex, str(ra), str(dec), channel, str(min_exptime),
        str(min_mjd), str(max_mjd), str(objname), str(use_fif),
        str(one_epoch), str(basedir), str(photpipe)) for dr in drs]

    if instrument=='irac':
        pool.map(run_dir_irac, var)

