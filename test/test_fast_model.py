#!/usr/bin/env python
"""Precision checks: numba quadratic interpolator vs scipy map_coordinates."""
import numpy as np
from scipy.ndimage import map_coordinates

from fmphot.analysis.photometry.interpolate import (
    map_quadratic, spline_sample_coords, spline_prefilter)


def _scipy_map(image, rows, cols):
    coords = np.array([rows, cols], dtype=np.float64)
    return map_coordinates(image, coords, order=2, mode='constant',
                           cval=0.0, prefilter=True)


def test_matches_scipy_interior_and_edges():
    rng = np.random.RandomState(0)
    image = rng.randn(21, 25)
    yy, xx = np.mgrid[-3:24:90j, -4:28:110j]
    rows = yy.ravel()
    cols = xx.ravel()
    got = map_quadratic(image, rows, cols)
    ref = _scipy_map(image, rows, cols)
    err = np.max(np.abs(got - ref))
    assert err < 1e-12, 'max abs error %s' % err


def test_prefiltered_path_matches():
    rng = np.random.RandomState(1)
    image = rng.randn(15, 15)
    rows = rng.uniform(-1, 16, size=500)
    cols = rng.uniform(-1, 16, size=500)
    filt = spline_prefilter(image)
    got = map_quadratic(filt, rows, cols, already_filtered=True)
    ref = _scipy_map(image, rows, cols)
    err = np.max(np.abs(got - ref))
    assert err < 1e-12, 'max abs error %s' % err


def test_spline_coords_match_new_phot_formula():
    ras = np.array([[197.45, 197.46], [197.44, 197.45]])
    decs = np.array([[-23.38, -23.37], [-23.39, -23.38]])
    ra0, dec0, dra, ddec = 197.45, -23.38, 1e-5, -2e-5
    scale, radius = 0.00048, 37
    xs, ys = spline_sample_coords(ras, decs, ra0, dec0, dra, ddec, scale, radius)
    xs_ref = ((ras - (ra0 + dra)) * np.cos(dec0 / (180.0 / np.pi)) / scale
              + radius).ravel()
    ys_ref = ((decs - (dec0 + ddec)) / scale + radius).ravel()
    assert np.max(np.abs(xs - xs_ref)) < 1e-14
    assert np.max(np.abs(ys - ys_ref)) < 1e-14


if __name__ == '__main__':
    test_matches_scipy_interior_and_edges()
    test_prefiltered_path_matches()
    test_spline_coords_match_new_phot_formula()
    print('fast_model precision tests passed')
