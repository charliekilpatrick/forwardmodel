"""Forward-model photometry: spline+PRF fit, interpolator, and optimizer.

Modules
-------
fit : Joint galaxy-spline and SN-amplitude photometry.
interpolate : Quadratic B-spline sampling matching ``map_coordinates``.
optimizer : Nelder–Mead and Levenberg–Marquardt minimizers.
spline_scan : Hold-out proxy for IRAC spline node spacing.
full_sub_test : Limited host-PRF + spline subtraction leaving AT2017gfo.
template_clean_test : In-sample 12-template host-clean proof.
"""
from fmphot.analysis.photometry import (
    fit, interpolate, optimizer, spline_scan, full_sub_test,
    template_clean_test)

__all__ = [
    'fit', 'interpolate', 'optimizer', 'spline_scan', 'full_sub_test',
    'template_clean_test',
]
