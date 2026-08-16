"""Prepare merged science/error/DQ frames and write photometry config.

Groups IRAC or NIRCam epoch directories, assigns template vs science
epochs, optionally injects fake stars, and writes the run config used
by forward-model photometry.
"""
import glob
from astropy.io import fits
from numpy import *
from builtins import max, min
import sys
import tqdm
import os
import shutil
from astropy.time import Time
from astropy import wcs
from astropy.coordinates import SkyCoord
from astropy import units as u
from photutils.aperture import CircularAperture

from fmphot.common.config import write_run_config
from fmphot.common.frames import target_on_chip

from fmphot.analysis.preprocess import coords as find_coords
from fmphot.analysis.preprocess import inject as inject_fake_stars
from fmphot.common import options
from fmphot.data import get_prf, get_prf_derivatives, get_spatially_varying

def do_it(cmd):
    """Print and run a shell command.

    Parameters
    ----------
    cmd : str
        Command passed to ``os.system``.
    """
    print(cmd)
    print(os.system(cmd))

def filter0(fls):
    """Drop IRAC calibration frames whose names contain ``_0000_0000_``.

    Parameters
    ----------
    fls : list of str
        Candidate FITS paths.

    Returns
    -------
    filtered : list of str
        Paths that are not calibration ``_0000_0000_`` frames.
    """
    return [item for item in fls if item.count('_0000_0000_') == 0]

max_ims = 1000 # 40 # Limit this to limit RAM or CPU time

def assign_group_epochs(groups, interactive=True, date_range=None,
    science_epochs=None):
    """Label each dither group as template (0) or a science epoch.

    Parameters
    ----------
    groups : list of dict
        Groups with ``drs``, ``mjds``, and ``files`` keys. Each dict
        is updated in place with an ``epoch`` integer.
    interactive : bool, optional
        If True and no ``science_epochs`` are given, prompt whether
        the transient is detectable in each group. Default is True.
    date_range : list or None, optional
        Optional ``[min_mjd, max_mjd]`` window. Groups fully inside
        become sequential science epochs; others are templates.
    science_epochs : list or None, optional
        Epoch directory basenames that should be science. Matching
        groups get sequential epoch numbers; others are 0.

    Returns
    -------
    groups : list of dict
        The same list, with ``epoch`` set on each group.

    Raises
    ------
    Exception
        If none of ``interactive``, ``date_range``, or
        ``science_epochs`` is provided.
    """
    current_epoch = 1
    science_set = set(options.normalize_epoch_names(science_epochs))
    date_range = date_range or []

    if science_set:
        for i, group in enumerate(groups):
            names = [os.path.basename(d) for d in group['drs']]
            min_mjd = min(group['mjds'])
            max_mjd = max(group['mjds'])
            t0 = Time(min_mjd, format='mjd')
            t1 = Time(max_mjd, format='mjd')
            print('Group start time is MJD={0}, {1}'.format(min_mjd,
                t0.datetime.strftime('%Y-%m-%dT%H:%M:%S')))
            print('Group end time is MJD={0}, {1}'.format(max_mjd,
                t1.datetime.strftime('%Y-%m-%dT%H:%M:%S')))
            if science_set.intersection(names):
                groups[i]['epoch'] = current_epoch
                current_epoch += 1
            else:
                groups[i]['epoch'] = 0
            print('Epoch is {0} ({1})'.format(groups[i]['epoch'],
                ', '.join(names)))
        return groups

    if interactive:
        for i, group in enumerate(groups):
            min_mjd = min(group['mjds'])
            max_mjd = max(group['mjds'])
            t0 = Time(min_mjd, format='mjd')
            t1 = Time(max_mjd, format='mjd')
            print('Group start time is {0}'.format(
                t0.datetime.strftime('%Y-%m-%dT%H:%M:%S')))
            print('Group end time is {0}'.format(
                t1.datetime.strftime('%Y-%m-%dT%H:%M:%S')))
            x=input('Transient is detectable in this epoch [y/n]? ')
            if 'y' in x:
                groups[i]['epoch']=current_epoch
                current_epoch += 1
            else:
                groups[i]['epoch']=0
        return groups

    if date_range:
        print(f'Date range is {date_range}')
        for i, group in enumerate(groups):
            min_mjd = min(group['mjds'])
            max_mjd = max(group['mjds'])
            t0 = Time(min_mjd, format='mjd')
            t1 = Time(max_mjd, format='mjd')
            print('Group start time is MJD={0}, {1}'.format(min_mjd,
                t0.datetime.strftime('%Y-%m-%dT%H:%M:%S')))
            print('Group end time is MJD={0}, {1}'.format(max_mjd,
                t1.datetime.strftime('%Y-%m-%dT%H:%M:%S')))
            if min_mjd >= date_range[0] and max_mjd <= date_range[1]:
                groups[i]['epoch']=current_epoch
                current_epoch += 1
            else:
                groups[i]['epoch']=0
            print(f'Epoch is {groups[i]["epoch"]}')
        return groups

    print('ERROR: subtraction_setup assumes interactive=True, '+\
        'date_range, or science_epochs is passed.')
    raise Exception('STOP!')

def check_epoch_assignment(groups):
    """Require at least one template and one science epoch.

    Parameters
    ----------
    groups : list of dict
        Groups after ``assign_group_epochs``, each with ``epoch``
        and optional ``files``.

    Returns
    -------
    groups : list of dict
        Unchanged input, if the assignment is valid.

    Raises
    ------
    Exception
        If no merged images exist, no template (epoch 0) was
        assigned, or no science epoch (>= 1) was assigned.
    """
    epoch_vals = [g.get('epoch') for g in groups if g.get('files')]
    if not epoch_vals:
        print('ERROR: no merged images found for subtraction setup.')
        print('Need cbcd + cbunc + (Rmask or bimsk) in each epoch directory.')
        raise Exception('STOP!')
    if 0 not in epoch_vals:
        print('ERROR: no template epochs (epoch=0) were assigned')
        raise Exception('STOP!')
    if max(epoch_vals) < 1:
        print('ERROR: no science epochs were assigned')
        raise Exception('STOP!')
    return groups

def setup_subtractions_irac(basedir, channel, ra, dec,
    email='ckilpatrick@northwestern.edu', clobber=True, interactive=True,
    date_range=[], offset=[0.0, 0.0], stamp_size=29, nprocesses=32,
    prf_version=4, sci_err_scale=20.0, niter=2, masking=False,
    mask_radius=2.0, fake_stars=False, fake_radius=4.0, fake_min_mag=18.0,
    fake_max_mag=24.0, science_epochs=None, template_epochs=None,
    include_epochs=None, subtract_radius=None, galaxy_fit_images=0,
    spline_node_arcsec=2.0, freeze_galaxy_on_templates=True,
    fit_host_prfs=False, max_host_prfs=15, nucleus_ra=None,
    nucleus_dec=None):
    """Merge IRAC CBCDs and write the photometry run config.

    Parameters
    ----------
    basedir : str
        Object/channel root containing ``utYYMMDD`` epoch folders.
    channel : str
        IRAC channel subdirectory, ``ch1`` or ``ch2``.
    ra : float
        Target right ascension in degrees. Frames that miss this
        position are skipped.
    dec : float
        Target declination in degrees.
    email : str, optional
        Contact address stored for historical scripts. Unused by
        the merge itself.
    clobber : bool, optional
        If True, delete each epoch's existing ``subtraction``
        directory before merging. Default is True.
    interactive : bool, optional
        Prompt for science vs template if neither ``date_range``
        nor ``science_epochs`` is set. Default is True.
    date_range : list, optional
        Optional ``[min_mjd, max_mjd]`` science window.
    offset : list of float, optional
        ``[dRA, dDec]`` in degrees added to the SN position for
        optional DQ masking. Default is ``[0.0, 0.0]``.
    stamp_size : int or None, optional
        Odd photometry patch size in native pixels. If None and
        ``subtract_radius`` is set, the stamp is derived from that
        radius. Default is 29.
    nprocesses : int, optional
        ``n_cpu`` written into the run config. Default is 32.
    prf_version : int, optional
        IRAC PRF version passed to ``setup_psf_files``. Default is 4.
    sci_err_scale : float, optional
        Error-scale applied to science-epoch frames when
        ``masking`` is False. Default is 20.0.
    niter : int, optional
        Photometry iteration count written as ``n_iter``. Default is 2.
    masking : bool, optional
        If True, flag a box around the SN in science DQ extensions
        instead of inflating science errors. Default is False.
    mask_radius : float, optional
        Half-width of the DQ mask box in arcseconds. Default is 2.0.
    fake_stars : bool, optional
        If True, inject a ring of fake stars into science frames.
        Default is False.
    fake_radius : float, optional
        Fake-star ring radius in arcseconds. Default is 4.0.
    fake_min_mag : float, optional
        Faint end of the uniform fake-star magnitude draw.
        Default is 18.0.
    fake_max_mag : float, optional
        Bright end of the uniform fake-star magnitude draw.
        Default is 24.0.
    science_epochs : list or None, optional
        Epoch directory names treated as science.
    template_epochs : list or None, optional
        Epoch directory names treated as templates. Combined with
        ``science_epochs`` when ``include_epochs`` is None.
    include_epochs : list or None, optional
        Explicit epoch directories to process. ``None`` builds the
        list from science/template arguments.
    subtract_radius : float or None, optional
        Requested subtraction radius in arcseconds; used to set
        ``stamp_size`` when that argument is None.
    galaxy_fit_images : int, optional
        ``galaxy_fit_nmax`` written into the run config (0 means
        no cap). Default is 0.
    spline_node_arcsec : float, optional
        Galaxy spline node spacing in arcseconds. Default is 2.
    freeze_galaxy_on_templates : bool, optional
        If True, fit the spline on template frames only.
        Default is True.
    fit_host_prfs : bool, optional
        Detect leftover host PRFs after the template spline.
        Default is False.
    max_host_prfs : int, optional
        Host-PRF catalog cap, including the nucleus.
    nucleus_ra, nucleus_dec : float or None, optional
        Host-nucleus coordinates in degrees.

    Returns
    -------
    config_path : str
        Path to the written run-config file.

    Raises
    ------
    Exception
        If epoch assignment cannot be determined, no valid CBCD
        directories exist, or no template/science epochs remain.
    """

    if include_epochs is None:
        include_epochs = options.include_epochs_from_args(science_epochs,
            template_epochs)

    if not interactive and not date_range and not science_epochs:
        print('ERROR: need interactive mode, a date range, or science epochs')
        raise Exception('STOP!')

    drs = options.filter_ut_dirs(basedir, include_epochs)

    mjds = []
    for dr in drs:
            print(f'Directory: {dr}')

            expr = os.path.join(dr, f'{channel}/*cbcd*fits')

            matches = glob.glob(expr)
            if not matches:
                print(f'WARNING: no cbcd files in {dr}, skipping')
                mjds.append(None)
                continue
            first_file = matches[0]
            print(f'First file: {first_file}')
            f = fits.open(first_file)
            mjds.append(f[0].header['MJD_OBS'])
            f.close()

    valid = [(d, m) for d, m in zip(drs, mjds) if m is not None]
    if not valid:
        print('ERROR: no valid epoch directories with cbcd files')
        raise Exception('STOP!')
    drs, mjds = [list(x) for x in zip(*valid)]

    for dr in drs:
            subtraction_dir = os.path.join(dr, 'subtraction')
            if os.path.exists(subtraction_dir) and clobber:
                shutil.rmtree(subtraction_dir)
            if not os.path.exists(subtraction_dir):
                os.makedirs(subtraction_dir)

            expr = os.path.join(dr, f'{channel}/*cbcd.fits')
            cbcds = filter0(glob.glob(expr))
            cbcds.sort()

            n_merged = 0
            n_exist = 0
            n_no_unc = 0
            n_no_mask = 0
            n_off = 0
            n_bimsk = 0
            for cbcd in cbcds:
                flname = os.path.basename(cbcd)

                f2name = cbcd.replace("cbcd.fits", "cbunc.fits")
                f3name = os.path.join(dr, channel, "Rmask",
                    flname.replace("cbcd.fits", "cbcd_rmask.fits"))
                f3bimsk = cbcd.replace("cbcd.fits", "bimsk.fits")

                if not os.path.exists(f2name):
                    n_no_unc += 1
                    continue
                if not os.path.exists(f3name):
                    if os.path.exists(f3bimsk):
                        f3name = f3bimsk
                        n_bimsk += 1
                    else:
                        n_no_mask += 1
                        continue

                f1merge = os.path.join(dr, 'subtraction',
                    flname.replace("cbcd.fits", "cbcd_merged.fits"))
                if os.path.exists(f1merge):
                    n_exist += 1
                    continue

                f1 = fits.open(cbcd)

                if not target_on_chip(f1[0].header, ra, dec):
                    f1.close()
                    n_off += 1
                    continue

                f1.append(f1[0])
                f1[0].data = zeros([0,0], dtype=float32)
                f1[1].name = "SCI"

                f2 = fits.open(f2name)
                f1.append(f2[0])
                f1[2].name = "ERR"
                f2.close()

                f3 = fits.open(f3name)
                f1.append(f3[0])
                f1[3].name = "DQ"
                f3.close()

                f1.writeto(f1merge, overwrite = True)
                f1.close()
                n_merged += 1

            print('Merged {0} images in {1} ({2} existed, {3} used bimsk, '
                '{4} off-target, {5} no unc, {6} no mask)'.format(
                n_merged, os.path.basename(dr), n_exist, n_bimsk,
                n_off, n_no_unc, n_no_mask))



    groups = []
    for i in range(len(drs)):
        if any([i in g['idx'] for g in groups]):
            continue

        group = {}
        group['idx']=[i]
        group['drs']=[drs[i]]
        group['mjds']=[mjds[i]]
        expr = os.path.join(basedir, drs[i], 'subtraction/*merged.fits')
        group['files']=list(glob.glob(expr))
        group['epoch']=None

        for j in range(len(drs)):
            if j != i:
                if mjds[j] > mjds[i] - 20. and mjds[j] < mjds[i] + 20.:
                    group['idx'].append(j)
                    group['drs'].append(drs[j])
                    group['mjds'].append(mjds[j])
                    expr = os.path.join(basedir, drs[j],
                        'subtraction/*merged.fits')
                    group['files'].extend(list(glob.glob(expr)))

        # Sort files by name
        group['files']=sorted(group['files'])

        groups.append(group)

    print('There are {0} groups'.format(len(groups)))

    # Sort in order of ascending MJD
    groups = sorted(groups, key=lambda x: min(x['mjds']))

    groups = assign_group_epochs(groups, interactive=interactive,
        date_range=date_range, science_epochs=science_epochs)
    check_epoch_assignment(groups)

    wd = os.path.join(basedir, 'subtraction')

    fls_group = []
    epochs = []
    errscale = []
    for i,group in enumerate(groups):
        if not group['files']:
            print('WARNING: no merged files for {0}, skipping'.format(
                group['drs']))
            continue
        fls_group.extend(group['files'])
        err_val = 1.
        epoch_val = group['epoch']
        if epoch_val>0 and not masking:
            err_val = sci_err_scale
        epochs.extend([epoch_val] * len(group['files']))
        errscale.extend([err_val] * len(group['files']))

        if masking and epoch_val!=0:
            for file in group['files']:
                print(f'Adding mask to {file}')
                hdu = fits.open(file)
                w = wcs.WCS(hdu["DQ"].header)
                snra = float(ra)+float(offset[0])
                sndec = float(dec)+float(offset[1])
                x,y = w.all_world2pix([[float(snra), float(sndec)]], 1)[0]

                # pixel scale in arcsec/pix
                pixscale = sqrt(float(hdu["DQ"].header['CD1_1'])**2 +\
                                   float(hdu["DQ"].header['CD1_2'])**2)
                pixscale = pixscale * 3600.0

                backmask = zeros(hdu["DQ"].data.shape, dtype=bool)
                backmask[int(y-mask_radius/pixscale):int(y+mask_radius/pixscale),
                    int(x-mask_radius/pixscale):int(x+mask_radius/pixscale)]=True

                # Bit #5 is not used for other purposes, so flip this for object
                # Should be 0 if no hit, 32 if hit
                radmask = hdu["DQ"].data & 32
                radmask = radmask!=32

                mask = backmask & radmask

                # Add 8 to all pixels in the mask thus flipping radmask
                hdu["DQ"].data[mask] += 32
                hdu.writeto(file, overwrite=True, output_verify='silentfix')


    psf_names = setup_psf_files(basedir, fls_group, channel, ra, dec,
        prf_version)

    # Inject fake stars into all non-template images
    if fake_stars:
        for i,group in enumerate(groups):
            epoch_val = group['epoch']
            if epoch_val!=0:
                # Create range of fake stars at input radius
                fwhm = 2.02 # This is actually FWHM of Ch2
                num_stars = 2 * pi * fake_radius / (1.5 * 2 * fwhm)
                num_stars = int(floor(num_stars))

                ras = [] ; decs = []
                coord = SkyCoord(ra, dec, unit='deg')

                if num_stars>0:
                    print(f'Injecting {num_stars} into epoch {epoch_val}')
                    mags = random.uniform(fake_min_mag, fake_max_mag, num_stars)

                    # Now get RA/Decs of stars
                    pas = 360.0 / num_stars * arange(num_stars)
                    for pa in pas:
                        newcoord = coord.directional_offset_by(pa*u.deg,
                            fake_radius * u.arcsec)
                        ras.append(newcoord.ra.degree)
                        decs.append(newcoord.dec.degree)

                for i,file in enumerate(group['files']):
                    inject_fake_stars.inject_stars(file, psf_names[i], ras,
                        decs, mags)

    if stamp_size is None and subtract_radius:
        stamp_size = options.stamp_from_subtract_radius(subtract_radius)
    stamp_size = int(stamp_size)
    if stamp_size % 2 == 0:
        stamp_size += 1

    spline_radius, spline_scale = options.irac_spline_params(
        stamp_size, node_arcsec=spline_node_arcsec)
    print('IRAC subtraction patch {0} px ({1:.1f} arcsec), '
        'splineradius={2}, splinepixelscale={3:.6e} deg ({4:.2f} arcsec)'.format(
        stamp_size, stamp_size * options.IRAC_PIXSCALE_ARCSEC,
        spline_radius, spline_scale, spline_scale * 3600.0))

    return write_run_config(
        basedir, images=fls_group, epochs=epochs, psfs=psf_names,
        ra=ra, dec=dec, instrument='irac', band=channel,
        n_cpu=nprocesses, n_iter=niter, patch=stamp_size,
        subtract_radius=subtract_radius, ra_offset=offset[0],
        dec_offset=offset[1], spline_radius=spline_radius,
        spline_pixel_scale=spline_scale,
        galaxy_fit_nmax=galaxy_fit_images, errscale=errscale,
        apodize=True, iterative_centroid=True, prf_version=prf_version,
        freeze_galaxy_on_templates=freeze_galaxy_on_templates,
        fit_host_prfs=fit_host_prfs, max_host_prfs=max_host_prfs,
        nucleus_ra=nucleus_ra, nucleus_dec=nucleus_dec)

def setup_subtractions_nircam(basedir, channel, ra, dec,
    email='ckilpatrick@northwestern.edu', clobber=True, interactive=True,
    date_range=[], offset=[0.0, 0.0], stamp_size=1001, nprocesses=32,
    prf_version=4, sci_err_scale=20.0, niter=2, masking=False,
    mask_radius=2.0, fake_stars=False, fake_radius=4.0, fake_min_mag=18.0,
    fake_max_mag=24.0, science_epochs=None, template_epochs=None,
    include_epochs=None):
    """Merge NIRCam sci/unc/msk cubes and write the photometry config.

    Parameters
    ----------
    basedir : str
        Object/channel root containing ``utYYMMDD`` epoch folders.
    channel : str
        NIRCam filter subdirectory (for example ``F200W``).
    ra : float
        Target right ascension in degrees.
    dec : float
        Target declination in degrees.
    email : str, optional
        Contact address stored for historical scripts. Unused by
        the merge itself.
    clobber : bool, optional
        If True, delete each epoch's existing ``subtraction``
        directory before merging. Default is True.
    interactive : bool, optional
        Prompt for science vs template if neither ``date_range``
        nor ``science_epochs`` is set. Default is True.
    date_range : list, optional
        Optional ``[min_mjd, max_mjd]`` science window.
    offset : list of float, optional
        ``[dRA, dDec]`` in degrees added to the SN position for
        optional DQ masking. Default is ``[0.0, 0.0]``.
    stamp_size : int, optional
        Photometry patch size in native pixels. Default is 1001.
    nprocesses : int, optional
        ``n_cpu`` written into the run config. Default is 32.
    prf_version : int, optional
        Stored in the run config; NIRCam PSFs come from WebbPSF.
        Default is 4.
    sci_err_scale : float, optional
        Error-scale applied to science-epoch frames when
        ``masking`` is False. Default is 20.0.
    niter : int, optional
        Photometry iteration count written as ``n_iter``. Default is 2.
    masking : bool, optional
        If True, flag a box around the SN in science DQ extensions.
        Default is False.
    mask_radius : float, optional
        Half-width of the DQ mask box in arcseconds. Default is 2.0.
    fake_stars : bool, optional
        If True, inject a ring of fake stars into science frames.
        Default is False.
    fake_radius : float, optional
        Fake-star ring radius in arcseconds. Default is 4.0.
    fake_min_mag : float, optional
        Faint end of the uniform fake-star magnitude draw.
        Default is 18.0.
    fake_max_mag : float, optional
        Bright end of the uniform fake-star magnitude draw.
        Default is 24.0.
    science_epochs : list or None, optional
        Epoch directory names treated as science.
    template_epochs : list or None, optional
        Epoch directory names treated as templates.
    include_epochs : list or None, optional
        Explicit epoch directories to process. ``None`` builds the
        list from science/template arguments.

    Returns
    -------
    config_path : str
        Path to the written run-config file.

    Raises
    ------
    Exception
        If epoch assignment cannot be determined or no
        template/science epochs remain.
    """

    if include_epochs is None:
        include_epochs = options.include_epochs_from_args(science_epochs,
            template_epochs)

    if not interactive and not date_range and not science_epochs:
        print('ERROR: need interactive mode, a date range, or science epochs')
        raise Exception('STOP!')

    drs = options.filter_ut_dirs(basedir, include_epochs)

    mjds = []
    for dr in drs:
            print(f'Directory: {dr}')

            expr = os.path.join(dr, f'{channel}/*_sci.fits')

            first_file = glob.glob(expr)[0]
            print(f'First file: {first_file}')
            f = fits.open(first_file)
            mjds.append(f[0].header['MJD_OBS'])
            f.close()

    for dr in drs:
            subtraction_dir = os.path.join(dr, 'subtraction')
            if os.path.exists(subtraction_dir) and clobber:
                shutil.rmtree(subtraction_dir)
            if not os.path.exists(subtraction_dir):
                os.makedirs(subtraction_dir)

            expr = os.path.join(dr, f'{channel}/*sci.fits')
            cbcds = filter0(glob.glob(expr))
            cbcds.sort()

            for cbcd in cbcds:
                flname = os.path.basename(cbcd)

                f2name = cbcd.replace("sci.fits", "unc.fits")
                f3name = cbcd.replace("sci.fits", "msk.fits")

                if not os.path.exists(f2name):
                    print(f'No uncertainty file {f2name}, continuing...')
                    continue
                if not os.path.exists(f3name):
                    print(f'No mask file {f3name}, continuing...')
                    continue

                f1merge = os.path.join(dr, 'subtraction',
                    flname.replace("sci.fits", "merged.fits"))
                if os.path.exists(f1merge):
                    print(f'{f1merge} exists, continuing...')
                    continue

                f1 = fits.open(cbcd)

                if not target_on_chip(f1[0].header, ra, dec):
                    f1.close()
                    continue


                f1.append(f1[0])
                f1[0].data = zeros([0,0], dtype=float32)
                f1[1].name = "SCI"

                f2 = fits.open(f2name)
                f1.append(f2[0])
                f1[2].name = "ERR"
                f2.close()

                f3 = fits.open(f3name)
                f1.append(f3[0])
                f1[3].name = "DQ"
                f3.close()

                f1.writeto(f1merge, overwrite = True)
                f1.info()
                f1.close()



    groups = []
    for i in range(len(drs)):
        if any([i in g['idx'] for g in groups]):
            continue

        group = {}
        group['idx']=[i]
        group['drs']=[drs[i]]
        group['mjds']=[mjds[i]]
        expr = os.path.join(basedir, drs[i], 'subtraction/*merged.fits')
        group['files']=list(glob.glob(expr))
        group['epoch']=None

        for j in range(len(drs)):
            if j != i:
                if mjds[j] > mjds[i] - 5. and mjds[j] < mjds[i] + 5.:
                    group['idx'].append(j)
                    group['drs'].append(drs[j])
                    group['mjds'].append(mjds[j])
                    expr = os.path.join(basedir, drs[j],
                        'subtraction/*merged.fits')
                    group['files'].extend(list(glob.glob(expr)))

        # Sort files by name
        group['files']=sorted(group['files'])

        groups.append(group)

    print('There are {0} groups'.format(len(groups)))

    # Sort in order of ascending MJD
    groups = sorted(groups, key=lambda x: min(x['mjds']))

    groups = assign_group_epochs(groups, interactive=interactive,
        date_range=date_range, science_epochs=science_epochs)
    check_epoch_assignment(groups)

    wd = os.path.join(basedir, 'subtraction')

    fls_group = []
    epochs = []
    errscale = []
    for i,group in enumerate(groups):
        if not group['files']:
            print('WARNING: no merged files for {0}, skipping'.format(
                group['drs']))
            continue
        fls_group.extend(group['files'])
        err_val = 1.
        epoch_val = group['epoch']
        if epoch_val>0 and not masking:
            err_val = sci_err_scale
        epochs.extend([epoch_val] * len(group['files']))
        errscale.extend([err_val] * len(group['files']))

        if masking and epoch_val!=0:
            for file in group['files']:
                print(f'Adding mask to {file}')
                hdu = fits.open(file)
                w = wcs.WCS(hdu["DQ"].header)
                snra = float(ra)+float(offset[0])
                sndec = float(dec)+float(offset[1])
                x,y = w.all_world2pix([[float(snra), float(sndec)]], 1)[0]

                # pixel scale in arcsec/pix
                pixscale = sqrt(float(hdu["DQ"].header['CD1_1'])**2 +\
                                   float(hdu["DQ"].header['CD1_2'])**2)
                pixscale = pixscale * 3600.0

                backmask = zeros(hdu["DQ"].data.shape, dtype=bool)
                backmask[int(y-mask_radius/pixscale):int(y+mask_radius/pixscale),
                    int(x-mask_radius/pixscale):int(x+mask_radius/pixscale)]=True

                # Bit #5 is not used for other purposes, so flip this for object
                # Should be 0 if no hit, 32 if hit
                radmask = hdu["DQ"].data & 32
                radmask = radmask!=32

                mask = backmask & radmask

                # Add 8 to all pixels in the mask thus flipping radmask
                hdu["DQ"].data[mask] += 32
                hdu.writeto(file, overwrite=True, output_verify='silentfix')


    psf_names = setup_nircam_psf_files(basedir, fls_group, channel, ra, dec)

    # Inject fake stars into all non-template images
    if fake_stars:
        for i,group in enumerate(groups):
            epoch_val = group['epoch']
            if epoch_val!=0:
                # Create range of fake stars at input radius
                fwhm = 2.02 # This is actually FWHM of Ch2
                num_stars = 2 * pi * fake_radius / (1.5 * 2 * fwhm)
                num_stars = int(floor(num_stars))

                ras = [] ; decs = []
                coord = SkyCoord(ra, dec, unit='deg')

                if num_stars>0:
                    print(f'Injecting {num_stars} into epoch {epoch_val}')
                    mags = random.uniform(fake_min_mag, fake_max_mag, num_stars)

                    # Now get RA/Decs of stars
                    pas = 360.0 / num_stars * arange(num_stars)
                    for pa in pas:
                        newcoord = coord.directional_offset_by(pa*u.deg,
                            fake_radius * u.arcsec)
                        ras.append(newcoord.ra.degree)
                        decs.append(newcoord.dec.degree)

                for i,file in enumerate(group['files']):
                    inject_fake_stars.inject_stars(file, psf_names[i], ras,
                        decs, mags)

    splineradius = int(stamp_size)
    if splineradius % 2 == 1:
        splineradius = splineradius - 1
    splineradius = int(splineradius / 2)

    return write_run_config(
        basedir, images=fls_group, epochs=epochs, psfs=psf_names,
        ra=ra, dec=dec, instrument='nircam', band=channel,
        n_cpu=nprocesses, n_iter=niter, patch=stamp_size,
        ra_offset=offset[0], dec_offset=offset[1],
        spline_radius=splineradius, spline_pixel_scale=0.00000861111,
        galaxy_fit_nmax=0, errscale=errscale,
        apodize=False, iterative_centroid=False, prf_version=prf_version)

def setup_nircam_psf_files(datadir, images, channel, ra, dec):
    """Build a WebbPSF NIRCam PSF and reuse it for every image.

    Parameters
    ----------
    datadir : str
        Run root; a ``psfs`` subdirectory is created here.
    images : list of str
        Merged science frames; length sets how many PSF paths
        are returned.
    channel : str
        NIRCam filter name assigned to ``webbpsf.NIRCam().filter``.
    ra : float
        Target RA in degrees (accepted for API symmetry; unused).
    dec : float
        Target Dec in degrees (accepted for API symmetry; unused).

    Returns
    -------
    psf_names : list of str
        Path to the written PSF, repeated once per image.
    """
    import webbpsf

    nc = webbpsf.NIRCam()
    nc.filter = channel

    psf = nc.calc_psf(oversample=5)

    psf_dir = os.path.join(datadir, 'psfs')
    if not os.path.exists(psf_dir):
        os.makedirs(psf_dir)

    prf_name = os.path.join(psf_dir, f'nircam_{channel}_psf.fits')

    nc.calc_psf(prf_name)

    hdu = fits.open(prf_name)
    hdu[0].header['OVRSAMPL']=5
    hdu.writeto(prf_name, overwrite=True)

    psf_names = [prf_name]*len(images)

    return(psf_names) 


def setup_psf_files(datadir, images, channel, ra, dec, prf_version):
    """Resolve IRAC PRFs, optionally evaluating spatial derivatives.

    Parameters
    ----------
    datadir : str
        Run root; a ``psfs`` subdirectory is created when the PRF
        is spatially varying.
    images : list of str
        Merged science frames used to evaluate pixel position.
    channel : str
        IRAC channel, ``ch1`` or ``ch2``.
    ra : float
        Target RA in degrees, used to pick the PRF sample point.
    dec : float
        Target Dec in degrees.
    prf_version : int
        Packaged PRF version (0, 1, 2, 4, or 5).

    Returns
    -------
    psf_names : list of str
        One PSF path per image. Spatially varying versions write
        a unique file; otherwise the shared PRF path is repeated.

    Raises
    ------
    Exception
        If a spatially varying PRF is requested but dx/dy files
        are missing.
    """

    prf = get_prf(int(channel.replace('ch','')), prf_version)
    spatial = get_spatially_varying(int(channel.replace('ch','')),
            prf_version)

    # Going to make a bunch of new psf files - first make PRF dir
    psf_dir = os.path.join(datadir, 'psfs')
    if not os.path.exists(psf_dir):
        os.makedirs(psf_dir)

    if spatial:

        # Need to do this image by image for given x/y
        dx_file, dy_file = get_prf_derivatives(
            int(channel.replace('ch','')), prf_version)
        if dx_file is None or dy_file is None:
            raise Exception('Spatially varying PRF is missing dx/dy files')

        psf_hdu = fits.open(prf)
        dx_hdu = fits.open(dx_file)
        dy_hdu = fits.open(dy_file)

        # Make one PSF file for each image
        psf_names = []
        for i,img in enumerate(images):

            hdu = fits.open(img)
            w = wcs.WCS(hdu[0].header)
            pix_xy = w.all_world2pix([[float(ra), float(dec)]], 1)[0]
            pix_xy = array(around(pix_xy), dtype=int32)

            psf_data = psf_hdu[0].data + (pix_xy[0]-128)*dx_hdu[0].data +\
                (pix_xy[1]-128)*dy_hdu[0].data

            img_base = os.path.basename(img)
            psf_name = img_base.replace('.fits','_psf.fits')
            psf_name = os.path.join(psf_dir, psf_name)

            newhdu = fits.PrimaryHDU()
            newhdu.header = psf_hdu[0].header
            newhdu.data = psf_data

            newhdu.writeto(psf_name, overwrite=True,
                output_verify='silentfix')
            psf_names.append(psf_name)

    else:
        psf_names = [prf]*len(images)

    return(psf_names)
