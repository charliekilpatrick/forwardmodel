"""Install and import checks for the fmphot package."""
import os
import shutil

import pytest

import fmphot
from fmphot import data as fmdata


def test_thread_env_defaults_to_one():
    from fmphot.common.threads import _THREAD_ENV, pin_thread_env

    pin_thread_env()
    for key in _THREAD_ENV:
        assert os.environ.get(key)


def test_version():
    from importlib.metadata import version
    from packaging.version import Version

    assert fmphot.__version__
    assert fmphot.__version__ == version('fmphot')
    Version(fmphot.__version__)


def test_modules_use_package_version():
    from fmphot.analysis.photometry import fit, optimizer

    assert not hasattr(fit, 'version')
    assert not hasattr(optimizer, 'version')
    assert 'version  ' in open(fit.__file__).read()
    assert '__version__' in open(fit.__file__).read()


def test_cli_reports_package_version():
    from fmphot.common import options

    with pytest.raises(SystemExit) as exc:
        options.parse_arguments(['--version'], require_coords=False)
    assert exc.value.code == 0


def test_data_files_installed():
    from fmphot.data import get_prf, bad_pixel_list_path
    assert fmdata.data_dir.is_dir()
    assert os.path.exists(os.path.join(fmdata.data_dir, 'catalog.json'))
    assert os.path.exists(get_prf(2, 5))
    assert os.path.exists(bad_pixel_list_path())


def test_core_imports():
    from fmphot.common import options
    from fmphot.analysis.preprocess import sort
    from fmphot.analysis.subtractions import stack
    from fmphot.analysis.photometry.interpolate import map_quadratic
    assert options is not None
    assert sort is not None
    assert stack is not None
    assert map_quadratic is not None


def test_console_scripts_registered():
    from importlib.metadata import entry_points
    eps = entry_points()
    if hasattr(eps, 'select'):
        names = {e.name for e in eps.select(group='console_scripts')}
    else:
        names = {e.name for e in eps.get('console_scripts', [])}
    assert 'fmphot' in names
    assert 'fmphot-download' in names
    assert 'download_spitzer' in names
    assert 'fmphot-clean' in names
    if shutil.which('fmphot') is None:
        return
    assert shutil.which('fmphot-download')
    assert shutil.which('download_spitzer')
    assert shutil.which('fmphot-clean')
    if 'fmphot-spline-scan' in names:
        assert shutil.which('fmphot-spline-scan')
