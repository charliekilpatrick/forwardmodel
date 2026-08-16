"""Forward-model photometry for Spitzer/IRAC and JWST/NIRCam.

The public analysis API lives under :mod:`fmphot.analysis.photometry`,
:mod:`fmphot.analysis.subtractions`, and :mod:`fmphot.analysis.preprocess`.
Packaged PRFs and calibration files are imported from :mod:`fmphot.data`.

Attributes
----------
__version__ : str
    Package version from git tags (setuptools-scm) or installed metadata.
"""
import fmphot.common.threads  # noqa: F401
from importlib.metadata import PackageNotFoundError, version as _pkg_version

try:
    from fmphot._version import version as __version__
except ImportError:
    try:
        __version__ = _pkg_version('fmphot')
    except PackageNotFoundError:
        __version__ = '0.0.0'
