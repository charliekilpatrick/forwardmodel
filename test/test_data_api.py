"""Standard import path for packaged PRF, PSF, and calibration files."""
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from fmphot import data as fmdata


def test_data_dir_is_the_package_data_tree():
    assert fmdata.data_dir.name == 'data'
    assert (fmdata.data_dir / 'catalog.json').is_file()


def test_catalog_lists_every_fits_product():
    catalog = fmdata.catalog()
    missing = []
    for row in catalog['irac_prfs']:
        for key in ('path', 'dx', 'dy'):
            rel = row.get(key)
            if rel and not (fmdata.data_dir / rel).is_file():
                missing.append(rel)
    for row in catalog['nircam_psfs']:
        if not (fmdata.data_dir / row['path']).is_file():
            missing.append(row['path'])
    assert missing == []


def test_get_prf_channel_aliases_and_version_fallback():
    path = fmdata.get_prf('ch2', 5)
    assert path.endswith('irac/prf/ch2/os5_v5_base.fits')
    assert Path(path).is_file()
    header = fits.getheader(path)
    assert int(header['CHANNEL']) == 2
    assert int(header['VERSION']) == 5
    assert int(header['OVRSAMPL']) == 5
    latest = fmdata.get_prf(2, 99)
    assert latest == path


def test_get_prf_derivatives_only_for_spatial_versions():
    dx, dy = fmdata.get_prf_derivatives(1, 5)
    assert dx.endswith('os5_v5_dx.fits')
    assert dy.endswith('os5_v5_dy.fits')
    assert Path(dx).is_file() and Path(dy).is_file()
    assert fmdata.get_spatially_varying(1, 5) == 1
    assert fmdata.get_prf_derivatives(2, 4) == (None, None)
    assert fmdata.get_spatially_varying(2, 4) == 0


def test_get_nircam_psf():
    path = fmdata.get_nircam_psf('F200W')
    assert path.endswith('nircam/psf/f200w.fits')
    assert Path(path).is_file()
    assert fmdata.get_nircam_prf('f200w') == path
    with pytest.raises(FileNotFoundError):
        fmdata.get_nircam_psf('f444w')


def test_list_prfs_filters():
    ch2 = fmdata.list_prfs(channel='ch2', oversample=5)
    assert {row['version'] for row in ch2} == {0, 1, 2, 4, 5}
    assert all(row['channel'] == 2 for row in ch2)


def test_pixel_area_map_is_json_not_fits():
    spec_path = fmdata.data_dir / 'calibration' / 'pixel_area_map.json'
    assert spec_path.is_file()
    assert not (fmdata.data_dir / 'blank_pam.fits').exists()
    spec = fmdata.pixel_area_map_spec()
    assert spec['naxis'] == [256, 256]
    assert spec['fill'] == 1.0
    pam = fmdata.load_pixel_area_map()
    assert pam.shape == (256, 256)
    assert pam.dtype == np.float64
    assert np.allclose(pam, 1.0)


def test_materialize_pixel_area_map(tmp_path):
    out = tmp_path / 'pam.fits'
    path = fmdata.materialize_pixel_area_map(out)
    data = fits.getdata(path)
    assert data.shape == (256, 256)
    assert np.allclose(data, 1.0)


def test_bad_pixels_are_text():
    path = Path(fmdata.bad_pixel_list_path())
    assert path.name == 'bad_pixels.txt'
    assert not (fmdata.data_dir / 'blank_bad_pixel_list.txt').exists()
    pixels = fmdata.load_bad_pixels()
    assert pixels.shape == (0, 2)


def test_load_bad_pixels_parses_xy(tmp_path, monkeypatch):
    listing = tmp_path / 'bad_pixels.txt'
    listing.write_text('# comment\n10 20\n3 4\n')
    monkeypatch.setattr(fmdata, 'bad_pixel_list_path', lambda: str(listing))
    pixels = fmdata.load_bad_pixels()
    assert pixels.tolist() == [[10, 20], [3, 4]]


def test_no_flat_legacy_filenames_in_data_root():
    root_fits = list(fmdata.data_dir.glob('*.fits'))
    assert root_fits == []
    assert not (fmdata.data_dir / 'blank_pam.fits').exists()
