"""On-chip tests shared by download, mopex, and subtraction setup."""
from __future__ import annotations

from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.wcs import NoConvergence


def target_on_chip(header, ra, dec, margin=0.0):
    """Return True if ``(ra, dec)`` lands inside the FITS image.

    Matches the cut used by subtraction setup and mopex: origin-1 WCS
    pixels with ``0 <= x <= NAXIS1`` and ``0 <= y <= NAXIS2``.

    Parameters
    ----------
    header : astropy.io.fits.Header
        Image WCS header.
    ra, dec : float
        ICRS coordinates in degrees.
    margin : float, optional
        Extra pixels allowed outside the array. Used only as a
        conservative catalog prefilter before download.

    Returns
    -------
    bool
    """
    try:
        wcs_obj = WCS(header)
        x, y = wcs_obj.all_world2pix([[float(ra), float(dec)]], 1)[0]
    except (NoConvergence, ValueError, KeyError, MemoryError):
        return False
    try:
        naxis1 = float(header['NAXIS1'])
        naxis2 = float(header['NAXIS2'])
    except (KeyError, TypeError, ValueError):
        return False
    pad = float(margin)
    return (-pad <= x <= naxis1 + pad) and (-pad <= y <= naxis2 + pad)


def header_from_sha_row(row):
    """Minimal TAN WCS header from an SHA Level-1 catalog row.

    Parameters
    ----------
    row : mapping
        SHA/Firefly columns including ``naxis*``, ``crpix*``, ``crval*``,
        ``cdelt*``, and ``crota2``.

    Returns
    -------
    astropy.io.fits.Header or None
        Header suitable for :func:`target_on_chip`, or None if the
        pointing keywords are missing.
    """
    try:
        header = fits.Header()
        header['NAXIS'] = 2
        header['NAXIS1'] = int(float(_cell(row, 'naxis1')))
        header['NAXIS2'] = int(float(_cell(row, 'naxis2')))
        header['CRPIX1'] = float(_cell(row, 'crpix1'))
        header['CRPIX2'] = float(_cell(row, 'crpix2'))
        header['CRVAL1'] = float(_cell(row, 'crval1', 'ra'))
        header['CRVAL2'] = float(_cell(row, 'crval2', 'dec'))
        header['CTYPE1'] = _cell(row, 'ctype1') or 'RA---TAN'
        header['CTYPE2'] = _cell(row, 'ctype2') or 'DEC--TAN'
        header['CDELT1'] = float(_cell(row, 'cdelt1'))
        header['CDELT2'] = float(_cell(row, 'cdelt2'))
        crota = _cell(row, 'crota2')
        if crota not in ('', None):
            header['CROTA2'] = float(crota)
    except (TypeError, ValueError, KeyError):
        return None
    return header


def catalog_row_on_target(row, ra, dec, margin=8.0):
    """True if the SHA row's WCS puts the target on (or near) the chip.

    ``margin`` is in pixels so a slightly stale catalog WCS does not
    drop an edge-on dither. The downloaded CBCD is still checked with
    :func:`target_on_chip` and ``margin=0``.

    Parameters
    ----------
    row : mapping
        SHA catalog row.
    ra, dec : float
        Target ICRS coordinates in degrees.
    margin : float, optional
        Extra pixels around the array.

    Returns
    -------
    bool
        True if the row should be downloaded. True also when the WCS
        cannot be built, so the FITS file can decide.
    """
    header = header_from_sha_row(row)
    if header is None:
        return True
    return target_on_chip(header, ra, dec, margin=margin)


def _row_has(row, name):
    """True if ``row`` has column or key ``name``.

    Parameters
    ----------
    row : mapping
        Table row or dict.
    name : str
        Column or key.

    Returns
    -------
    bool
    """
    if hasattr(row, 'colnames'):
        return name in row.colnames
    try:
        return name in row
    except TypeError:
        return False


def _cell(row, *names):
    """First non-empty cell among ``names``.

    Parameters
    ----------
    row : mapping
        Table row or dict.
    names : str
        Candidate column names, in order.
    """
    for name in names:
        if not _row_has(row, name):
            continue
        value = row[name]
        if value is None:
            continue
        if hasattr(value, 'mask') and bool(value.mask):
            continue
        text = str(value).strip()
        if text and text.upper() != 'NONE':
            return text
    return None
