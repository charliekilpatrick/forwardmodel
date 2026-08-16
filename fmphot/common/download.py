"""Download on-target Spitzer/IRAC CBCDs into a reduction --base-dir."""
from __future__ import annotations

import glob
import json
import os
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import requests
from astropy.io import fits
from astropy.table import Table, vstack
from astropy.time import Time

from fmphot.analysis.preprocess import sort as sort_files
from fmphot.common import options
from fmphot.common.frames import catalog_row_on_target, target_on_chip

SHA_QUERY_URI = (
    'https://sha.ipac.caltech.edu/applications/Spitzer/SHA/sticky/CmdSrv'
)
IBE_DATA_URI = 'https://irsa.ipac.caltech.edu/ibe/data/spitzer'

_GREEN = '\033[1;32;40m'
_END = '\033[0;0m'

_IRAC_WAVELENGTH = {
    'ch1': 'IRAC 3.6um',
    'ch2': 'IRAC 4.5um',
    'ch3': 'IRAC 5.4um',
    'ch4': 'IRAC 8.0um',
}

_PRODUCTS = ('cbcd', 'cbunc', 'bimsk')


def _cell_str(value):
    """Stringify a table cell, treating masked values as empty.

    Parameters
    ----------
    value : object
        Table cell.

    Returns
    -------
    str
    """
    if value is None:
        return ''
    if hasattr(value, 'mask') and np.any(value.mask):
        return ''
    return str(value)


def dest_name(externalname, filetype):
    """Local FITS name for a SHA product.

    Parameters
    ----------
    externalname : str
        SHA ``externalname`` or ``heritagefilename``.
    filetype : str
        Product suffix such as ``cbcd``, ``cbunc``, or ``bimsk``.

    Returns
    -------
    str
        Basename written under ``rawdata/``.
    """
    base = os.path.basename(str(externalname))
    return base.replace('bcd.fits', '{0}.fits'.format(filetype))


def ibe_url(row, filetype):
    """IRSA IBE URL for one Level-1 product.

    Parameters
    ----------
    row : mapping
        SHA catalog row with ``heritagefilename``.
    filetype : str
        ``cbcd``, ``cbunc``, or ``bimsk``.

    Returns
    -------
    str
    """
    path = _cell_str(row['heritagefilename'])
    if not path:
        path = _cell_str(row['externalname'])
    path = path.replace('_bcd.fits', '_{0}.fits'.format(filetype))
    if not path.startswith('/'):
        path = '/' + path
    if not path.startswith('/sha/'):
        path = '/sha/archive/proc/' + path.lstrip('/')
    return IBE_DATA_URI + path


def _firefly_payload(response):
    """Return the Firefly table dict, or raise if the query failed.

    Parameters
    ----------
    response : requests.Response
        CmdSrv ``tableSearch`` response.
    """
    payload = response.json()
    if isinstance(payload, list):
        if not payload:
            raise RuntimeError('SHA returned an empty response')
        payload = payload[0]
    if not isinstance(payload, dict):
        raise RuntimeError('SHA did not return a table')
    if str(payload.get('success', 'true')).lower() == 'false':
        raise RuntimeError(payload.get('cause1') or payload.get('error')
                           or 'SHA query failed')
    if 'tableData' not in payload:
        raise RuntimeError('SHA did not return a table')
    return payload


def _firefly_to_table(payload):
    """Convert a Firefly tableSearch payload to an astropy Table.

    Parameters
    ----------
    payload : dict
        Parsed Firefly JSON with ``tableData``.
    """
    names = [col['name'] for col in payload['tableData']['columns']]
    data = {name: [] for name in names}
    for row in payload['tableData']['data']:
        for name, value in zip(names, row):
            data[name].append(value)
    return Table(data)


def post_request(coord, size=0.25):
    """Query SHA for Level-1 BCDs around a pointing.

    The old DataService servlet is gone. This uses the Firefly
    ``bcdByPosition`` processor that the SHA web app uses.

    Parameters
    ----------
    coord : astropy.coordinates.SkyCoord
        Search center.
    size : float, optional
        Cone-search radius in degrees.

    Returns
    -------
    astropy.table.Table
        SHA catalog rows.

    Raises
    ------
    RuntimeError
        If the response is not a table.
    """
    position = '{0};{1};EQ_J2000'.format(coord.ra.degree, coord.dec.degree)
    session = requests.Session()
    page = 4000
    start = 0
    tables = []
    total = None
    while total is None or start < total:
        request = {
            'id': 'bcdByPosition',
            'position': position,
            'radius': float(size),
            'searchType': 'POSITION',
            'SearchMethod': 'Cone',
            'tbl_id': 'LEVEL_1',
            'startIdx': start,
            'pageSize': page,
        }
        response = session.post(
            SHA_QUERY_URI,
            data={'cmd': 'tableSearch',
                  'request': json.dumps(request)},
            timeout=180)
        response.raise_for_status()
        payload = _firefly_payload(response)
        tables.append(_firefly_to_table(payload))
        total = int(payload.get('totalRows', len(tables[-1])))
        got = len(payload['tableData']['data'])
        start += got
        if got == 0:
            break
    if not tables:
        return Table()
    if len(tables) == 1:
        return tables[0]
    return vstack(tables, metadata_conflicts='silent')


def flatten_rawdata(rawdir, filetypes):
    """Move nested ``*cbcd.fits`` (etc.) up into ``rawdir``.

    Parameters
    ----------
    rawdir : str
        Download directory.
    filetypes : sequence of str
        Product suffixes to flatten.

    Returns
    -------
    list of str
        Paths that were moved.
    """
    os.makedirs(rawdir, exist_ok=True)
    moved = []
    for filetype in filetypes:
        for path in glob.glob(os.path.join(rawdir, '**',
                                           '*{0}.fits'.format(filetype)),
                              recursive=True):
            dest = os.path.join(rawdir, os.path.basename(path))
            if os.path.abspath(path) == os.path.abspath(dest):
                continue
            if os.path.exists(dest):
                os.remove(path)
                continue
            shutil.move(path, dest)
            moved.append(dest)
    return moved


def filter_table(table, channel, date_range=None):
    """Keep IRAC rows for one channel and optional MJD window.

    Parameters
    ----------
    table : astropy.table.Table
        SHA catalog.
    channel : {'ch1', 'ch2', 'ch3', 'ch4'}
        IRAC channel.
    date_range : sequence of float, optional
        Inclusive ``[mjd0, mjd1]``.

    Returns
    -------
    astropy.table.Table
        Filtered rows.
    """
    if table is None or len(table) == 0:
        return table
    if 'modedisplayname' in table.colnames:
        imask = np.array(['IRAC' in _cell_str(row['modedisplayname'])
                          for row in table])
    else:
        imask = np.ones(len(table), dtype=bool)
    wave = _IRAC_WAVELENGTH.get(channel)
    if wave is None:
        raise ValueError('Bad IRAC channel {0}'.format(channel))
    if 'wavelength' in table.colnames:
        wavelengths = np.array([_cell_str(value).strip()
                                for value in table['wavelength']])
        table = table[imask & (wavelengths == wave)]
    elif 'channum' in table.colnames:
        want = channel.replace('ch', '')
        chans = np.array([_cell_str(value).strip()
                          for value in table['channum']])
        table = table[imask & (chans == want)]
    else:
        table = table[imask]
    if not date_range or len(date_range) != 2 or 'scet' not in table.colnames:
        return table
    try:
        times = Time(table['scet'])
    except Exception:
        try:
            times = Time(np.asarray(table['scet'], dtype=float), format='mjd')
        except Exception:
            print('WARNING: could not parse SHA scet column; skipping date filter')
            return table
    return table[(times.mjd >= date_range[0]) & (times.mjd <= date_range[1])]


def filter_on_target_rows(table, coord, margin=8.0):
    """Drop SHA rows whose catalog WCS puts the target off-chip.

    Parameters
    ----------
    table : astropy.table.Table
        Channel-filtered SHA catalog.
    coord : astropy.coordinates.SkyCoord
        Science target.
    margin : float, optional
        Extra pixels around NAXIS so edge dithers are not dropped.

    Returns
    -------
    astropy.table.Table
    """
    if table is None or len(table) == 0:
        return table
    ra = float(coord.ra.degree)
    dec = float(coord.dec.degree)
    keep = [catalog_row_on_target(row, ra, dec, margin=margin)
            for row in table]
    return table[np.array(keep, dtype=bool)]


def remove_product_trio(cbcd_path):
    """Delete the cbcd/cbunc/bimsk trio sharing ``cbcd_path``'s stem.

    Parameters
    ----------
    cbcd_path : str
        Path ending in ``cbcd.fits``.

    Returns
    -------
    list of str
        Paths that were removed.
    """
    removed = []
    for suffix in _PRODUCTS:
        path = cbcd_path.replace('cbcd.fits', '{0}.fits'.format(suffix))
        if os.path.exists(path):
            os.remove(path)
            removed.append(path)
    return removed


def keep_on_target_files(paths, coord):
    """Keep only products whose CBCD WCS contains ``coord``.

    Off-target cbcd/cbunc/bimsk files are deleted.

    Parameters
    ----------
    paths : sequence of str
        Local FITS paths.
    coord : astropy.coordinates.SkyCoord
        Science target.

    Returns
    -------
    list of str
        Paths that remain on disk and are on-target.
    """
    ra = float(coord.ra.degree)
    dec = float(coord.dec.degree)
    kept = []
    seen = set()
    for path in paths:
        cbcd = (path.replace('cbunc.fits', 'cbcd.fits')
                .replace('bimsk.fits', 'cbcd.fits'))
        if cbcd in seen:
            continue
        seen.add(cbcd)
        if not os.path.exists(cbcd):
            continue
        if target_on_chip(fits.getheader(cbcd), ra, dec):
            for suffix in _PRODUCTS:
                product = cbcd.replace('cbcd.fits', '{0}.fits'.format(suffix))
                if os.path.exists(product):
                    kept.append(product)
            continue
        print('Discarding off-target {0}'.format(os.path.basename(cbcd)))
        remove_product_trio(cbcd)
    return kept


def _download_url(url, dest, timeout=120):
    """Stream ``url`` to ``dest``.

    Parameters
    ----------
    url : str
        HTTP URL.
    dest : str
        Local path.
    timeout : float, optional
        Request timeout in seconds.

    Returns
    -------
    str or None
        ``dest`` on success, else None.
    """
    try:
        with requests.get(url, stream=True, timeout=timeout) as response:
            response.raise_for_status()
            tmp = dest + '.part'
            with open(tmp, 'wb') as handle:
                for chunk in response.iter_content(chunk_size=1 << 16):
                    if chunk:
                        handle.write(chunk)
            os.replace(tmp, dest)
        return dest
    except Exception as exc:
        if os.path.exists(dest + '.part'):
            os.remove(dest + '.part')
        print('WARNING: failed {0}: {1}'.format(os.path.basename(dest), exc))
        return None


def download_row(row, rawdir, filetypes=None, clobber=False):
    """Download one SHA frame's products from IBE into ``rawdir``.

    Parameters
    ----------
    row : astropy.table.Row
        SHA catalog row.
    rawdir : str
        Destination directory.
    filetypes : list of str, optional
        Products to extract. Default is ``cbcd``, ``cbunc``, ``bimsk``.
    clobber : bool, optional
        Overwrite existing files.

    Returns
    -------
    list of str
        Local FITS paths that are present after the call.
    """
    if filetypes is None:
        filetypes = list(_PRODUCTS)
    os.makedirs(rawdir, exist_ok=True)
    wanted = []
    missing = []
    for filetype in filetypes:
        dest = os.path.join(rawdir, dest_name(
            _cell_str(row['externalname']) or _cell_str(row['heritagefilename']),
            filetype))
        if os.path.exists(dest) and not clobber:
            wanted.append(dest)
        else:
            missing.append((filetype, dest))
    if not missing:
        return wanted

    print('Downloading {0}'.format(os.path.basename(missing[0][1])))
    for filetype, dest in missing:
        url = ibe_url(row, filetype)
        path = _download_url(url, dest)
        if path is None:
            continue
        wanted.append(path)
        sys.stdout.write('\rDownloaded {0}{1} [SUCCESS]{2}\n'.format(
            dest, _GREEN, _END))
    return wanted


def get_file(row, rawdir, filetype='cbcd', clobber=False):
    """Download one SHA product into ``rawdir``.

    Parameters
    ----------
    row : astropy.table.Row
        SHA catalog row.
    rawdir : str
        Destination directory.
    filetype : str, optional
        Product suffix. Default is ``cbcd``.
    clobber : bool, optional
        Overwrite an existing file.

    Returns
    -------
    str or None
        Local FITS path, or None if the product is missing.
    """
    paths = download_row(row, rawdir, filetypes=[filetype], clobber=clobber)
    return paths[0] if paths else None


def download_from_coord(coord, outdir='./', filetypes=None, channel='ch1',
                        size=0.25, clobber=False, date_range=None,
                        max_workers=4):
    """Download on-target CBCDs for one pointing into ``outdir``.

    Off-target frames (SN pixel outside the CBCD) are never kept in
    ``rawdata/``.

    Parameters
    ----------
    coord : astropy.coordinates.SkyCoord
        Search center and on-chip test position.
    outdir : str, optional
        Destination, typically ``base-dir/rawdata``.
    filetypes : list of str, optional
        Products to download.
    channel : str, optional
        IRAC channel.
    size : float, optional
        Cone-search radius in degrees.
    clobber : bool, optional
        Overwrite existing files.
    date_range : sequence of float, optional
        Inclusive MJD window.
    max_workers : int, optional
        Parallel IBE downloads.

    Returns
    -------
    list of str
        On-target FITS paths remaining in ``outdir``.
    """
    if filetypes is None:
        filetypes = list(_PRODUCTS)
    os.makedirs(outdir, exist_ok=True)
    table = post_request(coord, size=size)
    if table is not None and len(table) and 'scet' in table.colnames:
        table.sort('scet')
    table = filter_table(table, channel, date_range=date_range)
    n_chan = 0 if table is None else len(table)
    table = filter_on_target_rows(table, coord)
    n_on = 0 if table is None else len(table)
    print('SHA returned {0} {1} frames; {2} are on-target'.format(
        n_chan, channel, n_on))
    outfiles = []
    workers = max(int(max_workers), 1)
    if workers == 1 or n_on <= 1:
        for row in table:
            outfiles.extend(download_row(row, outdir, filetypes=filetypes,
                                         clobber=clobber))
    else:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = [
                pool.submit(download_row, row, outdir, filetypes, clobber)
                for row in table
            ]
            for future in as_completed(futures):
                outfiles.extend(future.result())
    flatten_rawdata(outdir, filetypes)
    return keep_on_target_files(outfiles, coord)


def download_and_organize(args):
    """Download into ``args.base_dir/rawdata`` and sort into ``utYYMMDD/band``.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI arguments (must include ``coord`` and ``band``).

    Returns
    -------
    str
        ``rawdata`` path if sorting is skipped, else ``base_dir``.
    """
    if args.instrument != 'irac':
        raise ValueError('download currently supports instrument=irac only')
    rawdir = args.download_dir
    options.message('Downloading to {0}'.format(rawdir))
    download_from_coord(
        args.coord, outdir=rawdir, channel=args.band,
        size=args.search_radius, clobber=not args.no_clobber,
        date_range=args.all_date_range or None,
        max_workers=getattr(args, 'nprocesses', 4))
    if args.skip_sort:
        return rawdir
    options.message('Sorting files in {0}'.format(args.base_dir))
    sort_files.sort_files_irac(args.base_dir, channel=args.band,
                               objname=args.object, one_epoch=args.one_epoch,
                               include_epochs=args.include_epochs)
    return args.base_dir


def main(argv=None):
    """Entry point for ``fmphot-download``.

    Parameters
    ----------
    argv : list of str, optional
        CLI tokens. Default is ``sys.argv[1:]``.
    """
    args = options.parse_arguments(
        argv, require_coords=True,
        usage='fmphot-download --base-dir DIR --ra RA --dec DEC [options]')
    download_and_organize(args)
