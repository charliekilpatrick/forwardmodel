"""Sort raw frames, mosaic epochs, and inject calibration helpers.

Modules
-------
sort : Group CBCDs/CRFs into ``utYYMMDD/<band>/``.
mosaic : mopex (IRAC) or drizzle (NIRCam) epoch mosaics.
inject : Fake-star injection into science frames.
coords : Peak-finding helper for mosaic coordinates.
"""
from fmphot.analysis.preprocess import coords, inject, mosaic, sort

__all__ = ['coords', 'inject', 'mosaic', 'sort']
