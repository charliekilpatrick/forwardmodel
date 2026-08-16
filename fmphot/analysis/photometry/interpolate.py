"""Numba kernels that reproduce scipy.ndimage.map_coordinates(order=2).

The original model evaluates a quadratic B-spline with prefilter=True and
mode='constant', cval=0. That is exactly:

    coeff = spline_filter(image, order=2, mode='constant')
    map_coordinates(coeff, coords, order=2, prefilter=False, mode='constant')

This module keeps the scipy spline_filter (small arrays; identical C code)
and replaces only the large sample loop with a parallel numba kernel that
uses the same weights and indexing as scipy 1.9+ ni_splines.c.

FFTs stay in numpy/scipy so convolution precision is unchanged.
"""
from __future__ import print_function

import os
import fmphot.common.threads as _fmphot_threads
_fmphot_threads.pin_thread_env()
# Process-level parallelism owns the cores (Jacobian columns / images).
# Keep numba single-threaded so workers do not oversubscribe.
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import numpy as np
from scipy.ndimage import spline_filter

try:
    from numba import njit, prange
    _HAS_NUMBA = True
except Exception:
    _HAS_NUMBA = False


def spline_prefilter(image):
    """Apply the same prefilter as ``map_coordinates(order=2, prefilter=True)``.

    Parameters
    ----------
    image : ndarray
        2-D array to filter.

    Returns
    -------
    ndarray
        Quadratic B-spline coefficients, float64.
    """
    return spline_filter(np.ascontiguousarray(image, dtype=np.float64),
                         order=2, output=np.float64, mode='constant')


if _HAS_NUMBA:
    @njit(cache=True, fastmath=False)
    def _quad_weights(delta):
        """Quadratic B-spline weights for a fractional offset.

        Parameters
        ----------
        delta : float
            ``x - floor(x + 0.5)``, in ``(-0.5, 0.5]``.

        Returns
        -------
        w0, w1, w2 : float
            Weights for the three neighboring samples.
        """
        # delta = x - floor(x + 0.5), in (-0.5, 0.5]  (scipy ni_splines.c)
        w1 = 0.75 - delta * delta
        y = 0.5 - delta
        w0 = 0.5 * y * y
        w2 = 1.0 - w0 - w1
        return w0, w1, w2

    @njit(cache=True, fastmath=False)
    def _mirror_idx(idx, length):
        """Mirror-extend an index the way scipy ``map_coordinates`` does.

        Parameters
        ----------
        idx : int
            Possibly out-of-range index.
        length : int
            Axis length.

        Returns
        -------
        int
            Index in ``[0, length)``.
        """
        # scipy NI_EXTEND_MIRROR / map_coordinate
        if length <= 1:
            return 0
        sz2 = 2 * length - 2
        if idx < 0:
            idx = sz2 * int((-idx) / sz2) + idx
            if idx <= 1 - length:
                idx = idx + sz2
            else:
                idx = -idx
        elif idx > length - 1:
            idx = idx - sz2 * int(idx / sz2)
            if idx >= length:
                idx = sz2 - idx
        return idx

    # parallel=True starts GNU/LLVM OpenMP in the parent. Later
    # multiprocessing.Pool fork() then aborts the workers.
    @njit(cache=True, fastmath=False)
    def _map_quadratic_const0(coeff, rows, cols, out):
        """Sample prefiltered coefficients at ``(rows, cols)`` with cval=0.

        Parameters
        ----------
        coeff : ndarray
            Prefiltered 2-D coefficients.
        rows, cols : ndarray
            Sample coordinates (axis 0, axis 1).
        out : ndarray
            Preallocated output, written in place.
        """
        nrow, ncol = coeff.shape
        n = rows.shape[0]
        rmax = nrow - 1.0
        cmax = ncol - 1.0
        for k in prange(n):
            r = rows[k]
            c = cols[k]
            # mode='constant': a sample outside [0, n-1] is cval
            if r < 0.0 or r > rmax or c < 0.0 or c > cmax:
                out[k] = 0.0
                continue
            sr = int(np.floor(r + 0.5)) - 1
            sc = int(np.floor(c + 0.5)) - 1
            wr0, wr1, wr2 = _quad_weights(r - np.floor(r + 0.5))
            wc0, wc1, wc2 = _quad_weights(c - np.floor(c + 0.5))
            val = 0.0
            for di in range(3):
                i = _mirror_idx(sr + di, nrow)
                if di == 0:
                    wr = wr0
                elif di == 1:
                    wr = wr1
                else:
                    wr = wr2
                for dj in range(3):
                    j = _mirror_idx(sc + dj, ncol)
                    if dj == 0:
                        wc = wc0
                    elif dj == 1:
                        wc = wc1
                    else:
                        wc = wc2
                    val += wr * wc * coeff[i, j]
            out[k] = val

    @njit(cache=True, fastmath=False)
    def _spline_sample_coords(ras, decs, ra0, dec0, dra, ddec, cosdec,
                              scale, radius, xs, ys):
        """Convert sky coordinates to spline-index coordinates in place.

        Parameters
        ----------
        ras, decs : ndarray
            Sky positions in degrees.
        ra0, dec0, dra, ddec : float
            Reference position and dither offsets in degrees.
        cosdec : float
            ``cos(dec0)`` in radians convention used by the fitter.
        scale : float
            Spline node spacing in degrees.
        radius : float
            Spline radius in nodes.
        xs, ys : ndarray
            Output arrays written in place.
        """
        n = ras.shape[0]
        for k in prange(n):
            xs[k] = (ras[k] - (ra0 + dra)) * cosdec / scale + radius
            ys[k] = (decs[k] - (dec0 + ddec)) / scale + radius
else:
    def _map_quadratic_const0(coeff, rows, cols, out):
        from scipy.ndimage import map_coordinates
        coords = np.vstack((rows, cols))
        out[:] = map_coordinates(coeff, coords, order=2, mode='constant',
                                 cval=0.0, prefilter=False)

    def _spline_sample_coords(ras, decs, ra0, dec0, dra, ddec, cosdec,
                              scale, radius, xs, ys):
        xs[:] = (ras - (ra0 + dra)) * cosdec / scale + radius
        ys[:] = (decs - (dec0 + ddec)) / scale + radius


def map_quadratic(image, rows, cols, already_filtered=False):
    """Evaluate ``image`` at ``(rows, cols)`` matching ``map_coordinates`` order=2.

    Parameters
    ----------
    image : ndarray
        2-D image or prefiltered coefficients.
    rows, cols : array_like
        1-D sample coordinates in the scipy convention (axis 0, axis 1).
    already_filtered : bool, optional
        If True, skip :func:`spline_prefilter`.

    Returns
    -------
    ndarray
        Sampled values, shape ``(len(rows),)``.
    """
    rows = np.ascontiguousarray(rows, dtype=np.float64)
    cols = np.ascontiguousarray(cols, dtype=np.float64)
    if already_filtered:
        coeff = np.ascontiguousarray(image, dtype=np.float64)
    else:
        coeff = spline_prefilter(image)
    out = np.empty(rows.shape[0], dtype=np.float64)
    _map_quadratic_const0(coeff, rows, cols, out)
    return out


def spline_sample_coords(ras, decs, ra0, dec0, dra, ddec, splinepixelscale,
                         splineradius):
    """Convert sky coordinates to spline-index coordinates.

    Parameters
    ----------
    ras, decs : array_like
        Sky positions in degrees (any shape; raveled internally).
    ra0, dec0 : float
        Reference RA/Dec in degrees.
    dra, ddec : float
        Dither offsets in degrees.
    splinepixelscale : float
        Node spacing in degrees.
    splineradius : float
        Spline radius in nodes.

    Returns
    -------
    xs, ys : ndarray
        1-D spline indices, same length as ``ras.size``.
    """
    ras1 = np.ascontiguousarray(np.ravel(ras), dtype=np.float64)
    decs1 = np.ascontiguousarray(np.ravel(decs), dtype=np.float64)
    xs = np.empty(ras1.shape[0], dtype=np.float64)
    ys = np.empty(decs1.shape[0], dtype=np.float64)
    cosdec = np.cos(dec0 / (180.0 / np.pi))
    _spline_sample_coords(ras1, decs1, float(ra0), float(dec0), float(dra),
                          float(ddec), float(cosdec), float(splinepixelscale),
                          float(splineradius), xs, ys)
    return xs, ys
