"""CLI parsing, coordinates, and epoch-directory helpers.

Negative declinations such as ``-23:22:53.343`` are accepted as positionals
because :class:`ArgumentParser` does not treat them as flags.
"""
import argparse
import glob
import math
import os
import sys
from fmphot import __version__
from astropy.coordinates import SkyCoord
import numpy as np
from astropy import units as u
from astropy.time import Time

IRAC_PIXSCALE_ARCSEC = 1.2


def stamp_from_subtract_radius(radius_arcsec, pixscale=IRAC_PIXSCALE_ARCSEC):
    """Odd stamp size in pixels covering a circular radius around the target.

    Parameters
    ----------
    radius_arcsec : float
        Half-width of the modeled region in arcseconds.
    pixscale : float, optional
        Native pixel scale in arcsec/pixel. Default is IRAC 1.2.

    Returns
    -------
    int
        Odd integer stamp size, at least 35 pixels.
    """
    n = int(math.ceil(2.0 * float(radius_arcsec) / float(pixscale))) + 1
    if n % 2 == 0:
        n += 1
    return max(int(n), 35)


def irac_spline_params(stamp_size, pixscale=IRAC_PIXSCALE_ARCSEC,
                       node_arcsec=2.0, target_coeffs=None, fill_frac=0.88,
                       min_s_arcsec=None):
    """Spline radius and pixel scale (deg) that fill most of the stamp.

    Default ``node_arcsec=2`` samples NGC 4993 near the IRAC FWHM.
    The older ``target_coeffs=900`` cap produced ~4" nodes and left
    ringing through the nucleus / AT2017gfo.

    Parameters
    ----------
    stamp_size : int
        Odd stamp size in native pixels.
    pixscale : float, optional
        Native pixel scale in arcsec/pixel.
    node_arcsec : float, optional
        Requested spline node spacing in arcseconds. Default is 2.
    target_coeffs : int or None, optional
        Optional cap on the number of coefficients. ``None`` does
        not coarsen the grid.
    fill_frac : float, optional
        Fraction of the stamp the spline disk should cover.
    min_s_arcsec : float or None, optional
        Floor on node spacing. Default is ``node_arcsec``.

    Returns
    -------
    radius : int
        Spline radius in nodes.
    s_deg : float
        Node spacing in degrees.
    """
    patch_arcsec = float(stamp_size) * float(pixscale)
    if min_s_arcsec is None:
        min_s_arcsec = float(node_arcsec)
    s_want = max(float(node_arcsec), float(min_s_arcsec))
    radius = max(int((fill_frac * patch_arcsec / s_want - 1.0) / 2.0), 8)
    if target_coeffs is not None:
        radius = min(radius, max(int(math.sqrt(float(target_coeffs) / math.pi)), 8))
    s_arcsec = fill_frac * patch_arcsec / (2 * radius + 1)
    s_deg = s_arcsec / 3600.0
    patch_deg = patch_arcsec / 3600.0
    if patch_deg <= s_deg * (2 * radius + 1) * 1.05:
        s_deg = patch_deg / ((2 * radius + 1) * 1.08)
    return int(radius), float(s_deg)

def message(msg):
    """Print a banner-wrapped status message.

    Parameters
    ----------
    msg : str
        Text to display.
    """
    print('\n\n'+msg+'\n'+'#'*80+'\n'+'#'*80+'\n\n')

def parse_two_floats(value):
    """Parse a string of two whitespace-separated floats.

    Parameters
    ----------
    value : str
        Input such as ``'1.0 2.0'``.

    Returns
    -------
    map
        Iterator of two floats.

    Raises
    ------
    argparse.ArgumentError
        If the string does not contain exactly two tokens.
    """
    values = value.split()
    if len(values) != 2:
        raise argparse.ArgumentError
    values = map(float, values)
    return(values)

def is_number(num):
    """Return True if ``num`` can be parsed as a float.

    Parameters
    ----------
    num : object
        Value to test.

    Returns
    -------
    bool
    """
    try:
        num = float(num)
    except ValueError:
        return(False)
    return(True)

def parse_coord(ra, dec):
    """Parse RA/Dec as sexagesimal or decimal degrees.

    Parameters
    ----------
    ra, dec : str
        Right ascension and declination.

    Returns
    -------
    astropy.coordinates.SkyCoord or None
        ICRS coordinate, or None if parsing fails.
    """
    if (not (is_number(ra) and is_number(dec)) and
        (':' not in ra and ':' not in dec)):
        error = 'ERROR: cannot interpret: {ra} {dec}'
        print(error.format(ra=ra, dec=dec))
        return(None)

    if (':' in ra and ':' in dec):
        # Input RA/DEC are sexagesimal
        unit = (u.hourangle, u.deg)
    else:
        unit = (u.deg, u.deg)

    try:
        coord = SkyCoord(ra, dec, frame='icrs', unit=unit)
        return(coord)
    except ValueError:
        error = 'ERROR: Cannot parse coordinates: {ra} {dec}'
        print(error.format(ra=ra,dec=dec))
        return(None)

def parse_channel_name(channel):
    """Normalize an IRAC channel label to ``ch1``–``ch4``.

    Parameters
    ----------
    channel : str
        Channel name or number.

    Returns
    -------
    str
        ``ch1``, ``ch2``, ``ch3``, or ``ch4``.
    """
    if not channel:
        print(f'ERROR: channel={channel} cannot be parsed')
        sys.exit()
    if '1' in str(channel):
        return('ch1')
    elif '2' in str(channel):
        return('ch2')
    elif '3' in str(channel):
        return('ch3')
    elif '4' in str(channel):
        return('ch4')

    print(f'ERROR: channel={channel} cannot be parsed')
    sys.exit()

def parse_date_range(date_range_data):
    """Convert a two-token date range to MJD bounds.

    The first token is an epoch (MJD or ISO). The second is either a
    relative offset in days or another epoch.

    Parameters
    ----------
    date_range_data : sequence of str
        Two tokens from the CLI.

    Returns
    -------
    list of float
        ``[mjd0, mjd1]``, or empty if parsing fails.
    """
    t0 = None
    date_range = []
    if is_number(date_range_data[0]):
        # Assume init date is MJD
        try:
            t0 = Time(date_range_data[0], format='mjd')
        except:
            pass
    else:
        try:
            t0 = Time(date_range_data[0])
        except:
            pass
    reldate = None ; t1 = None
    if is_number(date_range_data[1]):
        if float(date_range_data[1])<10000:
            reldate = float(date_range_data[1])
        else:
            try:
                t1 = Time(date_range_data[1], format='mjd')
            except:
                pass
    else:
        try:
            t1 = Time(date_range_data[1])
        except:
            pass

    if t0 and reldate:
        if reldate < 0:
            date_range = [t0.mjd + reldate, t0.mjd]
        else:
            date_range = [t0.mjd, t0.mjd + reldate]
        print(f'Interactive=False, date range={date_range}')
    elif t0 and t1:
        if t0 < t1:
            date_range = [t0.mjd, t1.mjd]
        else:
            date_range = [t1.mjd, t0.mjd]

    return(date_range)

def normalize_epoch_names(epochs):
    """Return basename epoch labels (``utYYMMDD``).

    Parameters
    ----------
    epochs : sequence of str or None
        Directory names or paths.

    Returns
    -------
    list of str
    """
    if not epochs:
        return []
    return [os.path.basename(str(e).rstrip('/')) for e in epochs]

def filter_ut_dirs(basedir, include_epochs=None):
    """List ``ut*`` epoch directories, optionally restricted.

    Parameters
    ----------
    basedir : str
        Reduction root.
    include_epochs : sequence of str, optional
        If set, only these basenames are returned.

    Returns
    -------
    list of str
        Absolute epoch directory paths.

    Raises
    ------
    Exception
        If a requested epoch directory is missing.
    """
    drs = sorted(glob.glob(os.path.join(basedir, "ut*")))
    include = normalize_epoch_names(include_epochs)
    if not include:
        return drs
    include_set = set(include)
    filtered = [d for d in drs if os.path.basename(d) in include_set]
    found = {os.path.basename(d) for d in filtered}
    missing = include_set - found
    if missing:
        print('ERROR: requested epoch directories not found: {0}'.format(
            ', '.join(sorted(missing))))
        raise Exception('STOP!')
    print('Using epoch directories: {0}'.format(
        ', '.join(os.path.basename(d) for d in filtered)))
    return filtered

def include_epochs_from_args(science_epochs=None, template_epochs=None):
    """Union of science and template epoch names, or None if unrestricted.

    Parameters
    ----------
    science_epochs, template_epochs : sequence of str, optional
        Epoch directory names.

    Returns
    -------
    list of str or None
        Combined names when templates are set, else None (use all epochs).
    """
    if not template_epochs:
        return None
    return normalize_epoch_names(list(science_epochs or []) +
        list(template_epochs))

def _is_negative_coord(token):
    """True for ``-23.3`` / ``-23:22:53.343`` so argparse does not treat them as flags.

    Parameters
    ----------
    token : str
        Raw argv token.

    Returns
    -------
    bool
    """
    if not token or token in ('-h', '--help') or token.startswith('--'):
        return False
    if not token.startswith('-') or len(token) < 2:
        return False
    return token[1].isdigit() or token[1] in '.:'


class ArgumentParser(argparse.ArgumentParser):
    """Argparse subclass that accepts negative sexagesimal declinations."""

    def _parse_optional(self, arg_string):
        """Treat negative coordinates as positionals, not flags.

        Parameters
        ----------
        arg_string : str
            Token from argv.

        Returns
        -------
        object or None
            Superclass result, or None to parse as a positional.
        """
        if _is_negative_coord(arg_string):
            return None
        return super()._parse_optional(arg_string)


def add_common_arguments(parser):
    """Add flags shared by ``fmphot``, ``fmphot-download``, and ``fmphot-clean``.

    Parameters
    ----------
    parser : argparse.ArgumentParser
        Parser to mutate in place.
    """
    parser.add_argument('--version', action='version',
                        version='%(prog)s {0}'.format(__version__))
    parser.add_argument('positionals', nargs='*',
                        help='Optional [base-dir] [ra] [dec], same as '
                        '--base-dir / --ra / --dec.')
    parser.add_argument('--base-dir', dest='base_dir', default=None,
                        help='Reduction root: rawdata/ and utYYMMDD/ live here.')
    parser.add_argument('--ra', dest='ra_opt', default=None,
                        help='Transient RA (hours:minutes:seconds or degrees). '
                        'Do not use the host-nucleus position.')
    parser.add_argument('--dec', dest='dec_opt', default=None,
                        help='Transient Dec (degrees or sexagesimal). '
                        'Do not use the host-nucleus position.')
    parser.add_argument('--band','--channel', type=str, default='ch1',
                        help='Band to reduce')
    parser.add_argument('--download', default=False, action='store_true',
                        help='Download IRAC CBCDs into --base-dir/rawdata.')
    parser.add_argument('--search-radius', type=float, default=0.25,
                        help='SHA cone-search radius in degrees.')
    parser.add_argument('--object', type=str, default=None,
                        help='Overwrite object name for all files with object')
    parser.add_argument('--mopex-dir', type=str, default='/data/software/mopex',
                        help='Base directory for mopex')
    parser.add_argument('--nprocesses', type=int, default=4,
                        help='Number of threads to use with multiprocessing')
    parser.add_argument('--min-exptime', type=float, default=10.0,
                        help='Minimum exposure time images to analyze')
    parser.add_argument('--no-clobber', default=False, action='store_true',
                        help='Do not clobber previous runs of pipeline')
    parser.add_argument('--science-date-range', default=None, type=str, nargs=2,
                        help='UT date (MJD, ISO, etc.) for date range of '+\
                        'range of science images.')
    parser.add_argument('--data-date-range', default=None, type=str, nargs=2,
                        help='UT date (MJD, ISO, etc.) for date range of '+\
                        'all data.')
    parser.add_argument('--science-epochs', default=None, type=str, nargs='+',
                        help='utYYMMDD directories to treat as science frames.')
    parser.add_argument('--template-epochs', default=None, type=str, nargs='+',
                        help='utYYMMDD directories to treat as templates. '+\
                        'If set, only these plus --science-epochs are used.')
    parser.add_argument('--stamp-size', default=None, type=float,
                        help='Stamp size in pixels (odd integer). If omitted '
                        'for IRAC, this is set from --subtract-radius.')
    parser.add_argument('--subtract-radius', default=75.0, type=float,
                        help='Half-width in arcsec of the modeled/subtracted '
                        'region around the target. Sets IRAC stamp size when '
                        '--stamp-size is omitted.')
    parser.add_argument('--galaxy-fit-images', default=0, type=int,
                        help='Max template images in the galaxy fit. 0 = all '
                        'templates (recommended).')
    parser.add_argument('--spline-node-arcsec', default=2.0, type=float,
                        help='IRAC galaxy spline node spacing in arcsec. '
                        '2.0 is the quality default; 1.2 is native IRAC; '
                        '4.0 is the old speed-oriented grid.')
    parser.add_argument('--fit-galaxy-on-all', default=False,
                        action='store_true',
                        help='Fit the galaxy spline on science+template '
                        'frames (SN still free on science). Default is '
                        'templates only.')
    parser.add_argument('--fit-host-prfs', default=False, action='store_true',
                        help='After the template spline, detect leftover '
                        'host point sources (never the transient) and '
                        'fit one shared PRF amplitude per source. The '
                        'catalog is pruned automatically. Frozen host '
                        'PRFs are applied to science frames.')
    parser.add_argument('--nucleus-ra', default='13:09:47.69',
                        help='Host-nucleus RA for --fit-host-prfs '
                        '(default NGC 4993).')
    parser.add_argument('--nucleus-dec', default='-23:23:02.49',
                        help='Host-nucleus Dec for --fit-host-prfs '
                        '(default NGC 4993).')
    parser.add_argument('--max-host-prfs', default=15, type=int,
                        help='Cap on auto-detected host PRFs, including '
                        'the nucleus (default 15). Weak sources are '
                        'pruned after the first amplitude solve.')
    parser.add_argument('--prf-version', default=2, type=int,
                        help='Version of the PRF to use from data directory.')
    parser.add_argument('--sn-offset', action='store', type=float,
                  help='RA/Dec offset in degrees from --ra/--dec to the '
                  'transient. Leave at 0,0 when --ra/--dec is the SN.',
                  default=[0.0, 0.0], nargs=2)
    parser.add_argument('--sci-err-scale', default=20.0, type=float,
                        help='Scale factor to use for error scaling of model '+\
                        'in science images (i.e., with transient emission).')
    parser.add_argument('--niterations', default=2, type=int,
                        help='Outer photometry iterations. Galaxy and '
                        'dithers are solved on iteration 0; later '
                        'iterations only re-fit SN amplitudes. 2 is enough.')
    parser.add_argument('--skip-sort', default=False, action='store_true',
                        help='Skip initial file sorting')
    parser.add_argument('--skip-initial-process', default=False,
        action='store_true', help='Skip initial file processing')
    parser.add_argument('--skip-subtraction', default=False,
        action='store_true', help='Skip subtraction setup and forward model')
    parser.add_argument('--skip-insert-subtractions', default=False,
        action='store_true', help='Skip final mosaicing with subtractions')
    parser.add_argument('--use-fif', default=False,
        action='store_true', help='Use a FIF table generated from ra/dec')
    parser.add_argument('--masking', default=False,
        action='store_true', help='Use masking instead of error scaling for '+\
        'science epochs.')
    parser.add_argument('--mask-radius', default=2.0, type=float,
        help='Radius (in arcsec) of masking.')
    parser.add_argument('--fake-stars', default=False,
        action='store_true', help='Inject fake stars into science images.')
    parser.add_argument('--fake-radius', default=4.0, type=float,
        help='Radius (in arcsec) to inject fake stars around RA/Dec.')
    parser.add_argument('--fake-min-mag', default=18.0, type=float,
        help='Minimum magnitude of injected fake stars.')
    parser.add_argument('--fake-max-mag', default=21.0, type=float,
        help='Maximum magnitude of injected fake stars.')
    parser.add_argument('--redo-mosaic', default=False,
        action='store_true', help='Redo the mosaic during subtraction setup.')
    parser.add_argument('--email', type=str,
        default='ckilpatrick@northwestern.edu',
        help='Email to message when subtraction process is finished')
    parser.add_argument('--one-epoch', default=False,
        action='store_true', help='Reduce all data as a single epoch.')
    parser.add_argument('--instrument', default='irac',
        help='Instrument we are reducing.  Current support for IRAC and NIRCam')


def resolve_location(args):
    """Fill ``base_dir`` / ``datadir`` / ``ra`` / ``dec`` from flags or positionals.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed arguments.

    Returns
    -------
    argparse.Namespace
        The same object, updated in place.
    """
    positionals = list(args.positionals or [])
    base_dir = args.base_dir
    ra = args.ra_opt
    dec = args.dec_opt
    if len(positionals) >= 3:
        base_dir = base_dir or positionals[0]
        ra = ra or positionals[1]
        dec = dec or positionals[2]
    elif len(positionals) == 2:
        ra = ra or positionals[0]
        dec = dec or positionals[1]
    elif len(positionals) == 1:
        base_dir = base_dir or positionals[0]
    args.base_dir = os.path.abspath(base_dir or '.')
    args.datadir = args.base_dir
    args.ra = ra
    args.dec = dec
    return args


def finalize_args(args, require_coords=True, usage=''):
    """Normalize instrument, coordinates, stamp size, and epoch lists.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed arguments.
    require_coords : bool, optional
        If True, exit when RA/Dec are missing or unparseable.
    usage : str, optional
        Usage string printed on coordinate errors.

    Returns
    -------
    argparse.Namespace
        Updated arguments.
    """
    args = resolve_location(args)
    args.instrument = str(args.instrument).lower()
    if args.instrument == 'irac':
        args.band = parse_channel_name(args.band)

    coord = None
    if args.ra is not None and args.dec is not None:
        coord = parse_coord(args.ra, args.dec)
        if coord is None:
            print(usage)
            raise SystemExit(1)
        args.ra = str(coord.ra.degree)
        args.dec = str(coord.dec.degree)
        args.coord = coord
    elif require_coords:
        print(usage or 'ERROR: --ra and --dec (or positional ra dec) are required')
        raise SystemExit(1)
    else:
        args.coord = None

    nucleus = parse_coord(args.nucleus_ra, args.nucleus_dec)
    if nucleus is None:
        print(usage or 'ERROR: --nucleus-ra and --nucleus-dec are unparseable')
        raise SystemExit(1)
    args.nucleus_ra = float(nucleus.ra.degree)
    args.nucleus_dec = float(nucleus.dec.degree)

    args.date_range = []
    args.all_date_range = []
    args.interactive = True

    if args.stamp_size is None:
        if args.instrument == 'irac':
            args.stamp_size = stamp_from_subtract_radius(args.subtract_radius)
        else:
            args.stamp_size = 1001
    else:
        args.stamp_size = int(args.stamp_size)
        if args.stamp_size % 2 == 0:
            args.stamp_size = args.stamp_size + 1
        args.stamp_size = int(args.stamp_size)

    if args.instrument == 'irac':
        radius_stamp = stamp_from_subtract_radius(args.subtract_radius)
        if args.stamp_size < radius_stamp:
            print('WARNING: --stamp-size {0} is smaller than --subtract-radius '
                '{1} arcsec ({2} px). Emission outside the stamp is not '
                'modeled.'.format(args.stamp_size, args.subtract_radius,
                radius_stamp))

    args.science_epochs = normalize_epoch_names(args.science_epochs)
    args.template_epochs = normalize_epoch_names(args.template_epochs)
    args.include_epochs = include_epochs_from_args(args.science_epochs,
        args.template_epochs)

    if args.science_epochs:
        args.interactive = False

    if args.science_date_range:
        date_range = parse_date_range(args.science_date_range)
        if len(date_range) == 2:
            args.interactive = False
            args.date_range = date_range

    if args.data_date_range:
        date_range = parse_date_range(args.data_date_range)
        if len(date_range) == 2:
            args.all_date_range = date_range

    args.download_dir = os.path.join(args.base_dir, 'rawdata')
    return args


def parse_arguments(argv=None, require_coords=True, usage=''):
    """Parse CLI arguments for the fmphot entry points.

    Parameters
    ----------
    argv : list of str, optional
        Tokens to parse. Default is ``sys.argv[1:]``.
    require_coords : bool, optional
        If True, RA/Dec are required.
    usage : str, optional
        Parser description / error usage.

    Returns
    -------
    argparse.Namespace
        Normalized arguments.
    """
    parser = ArgumentParser(description=usage or 'fmphot')
    add_common_arguments(parser)
    args = parser.parse_args(argv)
    return finalize_args(args, require_coords=require_coords, usage=usage)
