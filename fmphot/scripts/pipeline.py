#!/usr/bin/env python
"""``fmphot`` console entry: sort, mosaic, fit, insert, and stack."""
import fmphot.common.threads  # noqa: F401
import os
import sys
import time

from fmphot.analysis.photometry.fit import run_phot
from fmphot.analysis.preprocess import mosaic, sort
from fmphot.analysis.subtractions import insert, setup, stack
from fmphot.common import download, options


def abort_if_photometry_failed(status):
    """Exit if photometry failed so stale residuals are not stacked.

    Parameters
    ----------
    status : int
        Process or function status (0 = success).

    Raises
    ------
    SystemExit
        If ``status`` is nonzero.
    """
    if status != 0:
        raise SystemExit(
            'Photometry failed (status {0}); not stacking stale '
            'residuals.'.format(status))


def main(argv=None):
    """Run the full reduction pipeline.

    Parameters
    ----------
    argv : list of str, optional
        CLI tokens. Default is ``sys.argv[1:]``.
    """
    start = time.time()
    args = options.parse_arguments(
        argv, require_coords=True,
        usage='fmphot --base-dir DIR --ra RA --dec DEC [options]')

    command = ' '.join(sys.argv if argv is None else [sys.argv[0]] + list(argv))
    options.message(f'Starting: {command}')

    if args.download:
        download.download_and_organize(args)
    elif not args.skip_sort:
        options.message('Sorting files in ' + args.datadir)
        if args.instrument == 'irac':
            sort.sort_files_irac(args.datadir, channel=args.band,
                objname=args.object, one_epoch=args.one_epoch,
                include_epochs=args.include_epochs)
        elif args.instrument == 'nircam':
            sort.sort_files_nircam(args.datadir, channel=args.band,
                objname=args.object, one_epoch=args.one_epoch,
                include_epochs=args.include_epochs)

    if not args.skip_initial_process:
        if not os.path.exists(args.mopex_dir) and args.instrument == 'irac':
            print(f'mopex directory {args.mopex_dir} does not exist')
            print('mopex is required to continue')
            print('Install mopex and use --mopex-dir to continue')
            sys.exit(1)

        options.message('Initial processing')
        mosaic.initial_process(args.datadir, args.mopex_dir, args.ra,
            args.dec, args.object, channel=args.band,
            nprocesses=args.nprocesses, min_exptime=args.min_exptime,
            date_range=args.all_date_range, use_fif=args.use_fif,
            one_epoch=args.one_epoch, instrument=args.instrument,
            include_epochs=args.include_epochs)

    clobber = not args.no_clobber

    if args.fit_galaxy_on_all:
        options.message(
            'WARNING: --fit-galaxy-on-all lets the galaxy spline '
            'absorb the transient. Leave it off to recover a '
            'point source at --ra/--dec.')

    if not args.skip_subtraction:
        options.message('Subtraction setup')
        if args.instrument == 'irac':
            run_file = setup.setup_subtractions_irac(
                args.datadir, args.band, args.ra, args.dec,
                email=args.email, clobber=clobber,
                interactive=args.interactive, date_range=args.date_range,
                offset=args.sn_offset, stamp_size=args.stamp_size,
                nprocesses=args.nprocesses, prf_version=args.prf_version,
                sci_err_scale=args.sci_err_scale, niter=args.niterations,
                masking=args.masking, mask_radius=args.mask_radius,
                fake_stars=args.fake_stars, fake_radius=args.fake_radius,
                fake_min_mag=args.fake_min_mag, fake_max_mag=args.fake_max_mag,
                science_epochs=args.science_epochs,
                template_epochs=args.template_epochs,
                include_epochs=args.include_epochs,
                subtract_radius=args.subtract_radius,
                galaxy_fit_images=args.galaxy_fit_images,
                spline_node_arcsec=args.spline_node_arcsec,
                freeze_galaxy_on_templates=not args.fit_galaxy_on_all,
                fit_host_prfs=args.fit_host_prfs,
                max_host_prfs=args.max_host_prfs,
                nucleus_ra=args.nucleus_ra,
                nucleus_dec=args.nucleus_dec)
        elif args.instrument == 'nircam':
            run_file = setup.setup_subtractions_nircam(
                args.datadir, args.band, args.ra, args.dec,
                email=args.email, clobber=clobber,
                interactive=args.interactive, date_range=args.date_range,
                offset=args.sn_offset, stamp_size=args.stamp_size,
                nprocesses=args.nprocesses, prf_version=args.prf_version,
                sci_err_scale=args.sci_err_scale, niter=args.niterations,
                masking=args.masking, mask_radius=args.mask_radius,
                fake_stars=args.fake_stars, fake_radius=args.fake_radius,
                fake_min_mag=args.fake_min_mag, fake_max_mag=args.fake_max_mag,
                science_epochs=args.science_epochs,
                template_epochs=args.template_epochs,
                include_epochs=args.include_epochs)

        options.message('Running photometry')
        os.chdir(args.datadir)
        run_phot(run_file)

    if not args.skip_insert_subtractions:
        options.message('Subtracting models from data')
        if args.instrument == 'irac':
            insert.insert_into_subtractions(
                args.datadir, args.mopex_dir, args.band, args.object,
                args.fake_stars, email=args.email)
            stack.stack_all_epochs(
                args.datadir, float(args.ra), float(args.dec),
                args.object, args.band)
        elif args.instrument == 'nircam':
            insert.insert_into_subtractions_nircam(
                args.datadir, args.mopex_dir, args.band, args.object,
                args.fake_stars, email=args.email)

    total_time = time.time() - start
    message = f'Finished with: {command}\n'
    message += f'It took {total_time} seconds to complete this script.'
    options.message(message)


if __name__ == '__main__':
    main()
