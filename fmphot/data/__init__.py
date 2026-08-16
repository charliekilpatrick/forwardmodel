"""Packaged PRF/PSF and calibration products.

Import calibration files through this module instead of hard-coded paths::

    from fmphot.data import get_prf, load_pixel_area_map, load_bad_pixels
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from astropy.io import fits

__all__ = [
    'data_dir',
    'catalog',
    'list_prfs',
    'get_prf',
    'get_prf_derivatives',
    'get_nircam_psf',
    'get_nircam_prf',
    'get_spatially_varying',
    'pixel_area_map_spec',
    'load_pixel_area_map',
    'materialize_pixel_area_map',
    'bad_pixel_list_path',
    'load_bad_pixels',
]

data_dir = Path(__file__).resolve().parent


def _load_catalog():
    """Read ``catalog.json`` from the package data directory.

    Returns
    -------
    dict
        Inventory of IRAC PRFs, NIRCam PSFs, and calibration files.
    """
    with open(data_dir / 'catalog.json') as handle:
        return json.load(handle)


def catalog():
    """Return the packaged-data inventory.

    Returns
    -------
    dict
        A new dictionary loaded from ``catalog.json`` on each call.
    """
    return _load_catalog()


def _abspath(relpath):
    """Resolve a catalog-relative path against :data:`data_dir`.

    Parameters
    ----------
    relpath : str
        Path relative to the package data directory.

    Returns
    -------
    str
        Absolute filesystem path.
    """
    return str((data_dir / relpath).resolve())


def _channel_int(channel):
    """Normalize ``ch2`` / ``IRAC2`` / ``2`` to an integer channel.

    Parameters
    ----------
    channel : str or int
        IRAC channel label.

    Returns
    -------
    int
        Channel number (1–4).
    """
    text = str(channel).lower().replace('ch', '').replace('irac', '')
    return int(text)


def list_prfs(channel=None, oversample=None):
    """IRAC PRF catalog entries, optionally filtered.

    Parameters
    ----------
    channel : str or int, optional
        Restrict to this IRAC channel.
    oversample : int, optional
        Restrict to this oversampling factor.

    Returns
    -------
    list of dict
        Matching catalog rows.
    """
    rows = list(_load_catalog()['irac_prfs'])
    if channel is not None:
        ch = _channel_int(channel)
        rows = [row for row in rows if int(row['channel']) == ch]
    if oversample is not None:
        rows = [row for row in rows if int(row['oversample']) == int(oversample)]
    return rows


def _match_prf(channel, version, oversample=5):
    """Return the catalog row for a channel/version, else the newest version.

    Parameters
    ----------
    channel : str or int
        IRAC channel.
    version : int
        Requested PRF version.
    oversample : int, optional
        Oversampling factor. Default is 5.

    Returns
    -------
    dict
        Catalog row for the PRF.

    Raises
    ------
    FileNotFoundError
        If no PRF exists for the channel and oversample.
    """
    rows = list_prfs(channel=channel, oversample=oversample)
    if not rows:
        raise FileNotFoundError(
            'No IRAC PRF for channel={0} oversample={1}'.format(
                channel, oversample))
    wanted = int(version)
    for row in rows:
        if int(row['version']) == wanted:
            return row
    rows = sorted(rows, key=lambda item: int(item['version']))
    return rows[-1]


def get_prf(channel, version, oversample=5):
    """Absolute path to the IRAC PRF FITS for this channel and version.

    Parameters
    ----------
    channel : str or int
        IRAC channel.
    version : int
        PRF version (falls back to the newest packaged version).
    oversample : int, optional
        Oversampling factor. Default is 5.

    Returns
    -------
    str
        Absolute path to the PRF FITS file.

    Raises
    ------
    FileNotFoundError
        If the catalog path is missing on disk.
    """
    row = _match_prf(channel, version, oversample=oversample)
    path = _abspath(row['path'])
    if not Path(path).is_file():
        raise FileNotFoundError(path)
    return path


def get_prf_derivatives(channel, version, oversample=5):
    """Paths to spatially varying PRF derivative FITS files.

    Parameters
    ----------
    channel : str or int
        IRAC channel.
    version : int
        PRF version.
    oversample : int, optional
        Oversampling factor. Default is 5.

    Returns
    -------
    dx, dy : str or None
        Absolute paths, or ``(None, None)`` if the PRF is not spatial.
    """
    row = _match_prf(channel, version, oversample=oversample)
    if not row.get('spatial') or not row.get('dx') or not row.get('dy'):
        return None, None
    return _abspath(row['dx']), _abspath(row['dy'])


def get_nircam_psf(filter_name, oversample=5):
    """Absolute path to a packaged NIRCam PSF.

    Parameters
    ----------
    filter_name : str
        Filter, e.g. ``f200w``.
    oversample : int, optional
        Oversampling factor. Default is 5.

    Returns
    -------
    str
        Absolute path to the PSF FITS file.

    Raises
    ------
    FileNotFoundError
        If no matching packaged PSF exists.
    """
    key = str(filter_name).lower().replace('nircam_', '').replace('_psf', '')
    for row in _load_catalog()['nircam_psfs']:
        if row['filter'].lower() == key and int(row['oversample']) == int(oversample):
            path = _abspath(row['path'])
            if not Path(path).is_file():
                raise FileNotFoundError(path)
            return path
    raise FileNotFoundError(
        'No NIRCam PSF for filter={0} oversample={1}'.format(
            filter_name, oversample))


def get_nircam_prf(channel, oversample=5):
    """Alias for :func:`get_nircam_psf` (historical name).

    Parameters
    ----------
    channel : str
        NIRCam filter name.
    oversample : int, optional
        Oversampling factor. Default is 5.

    Returns
    -------
    str
        Absolute path to the PSF FITS file.
    """
    return get_nircam_psf(channel, oversample=oversample)


def get_spatially_varying(channel, version, oversample=5):
    """Whether the IRAC PRF has dx/dy spatial components.

    Parameters
    ----------
    channel : str or int
        IRAC channel.
    version : int
        PRF version.
    oversample : int, optional
        Oversampling factor. Default is 5.

    Returns
    -------
    int
        ``1`` if spatial derivatives exist, else ``0``.
    """
    row = _match_prf(channel, version, oversample=oversample)
    return 1 if row.get('spatial') else 0


def pixel_area_map_spec():
    """JSON spec for the identity pixel-area map.

    Returns
    -------
    dict
        Keys include ``naxis``, ``fill``, and ``dtype``.
    """
    rel = _load_catalog()['calibration']['pixel_area_map']
    with open(data_dir / rel) as handle:
        return json.load(handle)


def load_pixel_area_map():
    """Identity PAM array (all ones) from the JSON spec.

    Returns
    -------
    ndarray
        Array of shape ``naxis`` filled with the spec value.
    """
    spec = pixel_area_map_spec()
    shape = tuple(int(n) for n in spec['naxis'])
    return np.full(shape, float(spec['fill']), dtype=np.dtype(spec['dtype']))


def materialize_pixel_area_map(path=None):
    """Write a FITS PAM for code that still opens a file path.

    The source of truth is ``calibration/pixel_area_map.json``. The FITS
    file is generated on demand and is not stored in the repository.

    Parameters
    ----------
    path : str or path-like, optional
        Output FITS path. Default is the packaged calibration location.

    Returns
    -------
    str
        Absolute path of the written FITS file.
    """
    if path is None:
        path = data_dir / 'calibration' / 'pixel_area_map.fits'
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    data = load_pixel_area_map()
    fits.PrimaryHDU(data).writeto(path, overwrite=True)
    return str(path.resolve())


def bad_pixel_list_path():
    """Absolute path to the extra bad-pixel text list.

    Returns
    -------
    str
        Path to ``calibration/bad_pixels.txt``.
    """
    rel = _load_catalog()['calibration']['bad_pixels']
    return _abspath(rel)


def load_bad_pixels():
    """Load extra bad pixels from the packaged text list.

    Returns
    -------
    ndarray
        Shape ``(N, 2)`` of 1-indexed ``x, y`` pixels. Empty if none.
    """
    path = bad_pixel_list_path()
    rows = []
    with open(path) as handle:
        for line in handle:
            text = line.split('#', 1)[0].strip()
            if not text:
                continue
            parts = text.split()
            if len(parts) < 2:
                raise ValueError('Bad pixel line must be "x y": {0!r}'.format(line))
            rows.append((float(parts[0]), float(parts[1])))
    if not rows:
        return np.zeros((0, 2), dtype=np.int32)
    return np.array(rows, dtype=np.int32)


