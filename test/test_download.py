"""Shared CLI and download layout (no network)."""
import os

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from astropy.coordinates import SkyCoord
from astropy import units as u

from fmphot.common import download, frames, options
from fmphot.scripts import clean as clean_script


RA_SEX = '13:09:48.085'
DEC_SEX = '-23:22:53.343'
RA_DEG = '197.45035416666664'
DEC_DEG = '-23.381484166666667'


def test_parse_flag_base_dir_ra_dec(tmp_path):
    args = options.parse_arguments([
        '--base-dir', str(tmp_path),
        '--ra', RA_SEX, '--dec', DEC_SEX,
        '--band', 'ch2',
    ])
    assert args.base_dir == str(tmp_path.resolve())
    assert args.datadir == args.base_dir
    assert abs(float(args.ra) - float(RA_DEG)) < 1e-8
    assert abs(float(args.dec) - float(DEC_DEG)) < 1e-8
    assert args.band == 'ch2'
    assert args.download_dir == os.path.join(args.base_dir, 'rawdata')
    assert args.coord is not None


def test_parse_positional_triple_still_works(tmp_path):
    args = options.parse_arguments([
        str(tmp_path), RA_SEX, DEC_SEX, '--band', '2',
    ])
    assert args.base_dir == str(tmp_path.resolve())
    assert args.band == 'ch2'
    assert abs(float(args.ra) - float(RA_DEG)) < 1e-8


def test_parse_negative_dec_as_flag_value(tmp_path):
    args = options.parse_arguments([
        '--base-dir', str(tmp_path),
        '--ra', RA_DEG, '--dec', DEC_DEG,
    ])
    assert abs(float(args.dec) - float(DEC_DEG)) < 1e-8


def test_parse_two_positionals_plus_base_dir(tmp_path):
    args = options.parse_arguments([
        RA_SEX, DEC_SEX, '--base-dir', str(tmp_path),
    ])
    assert args.base_dir == str(tmp_path.resolve())
    assert abs(float(args.ra) - float(RA_DEG)) < 1e-8


def test_clean_does_not_require_coords(tmp_path):
    args = options.parse_arguments(
        ['--base-dir', str(tmp_path)], require_coords=False)
    assert args.base_dir == str(tmp_path.resolve())
    assert args.coord is None
    assert args.ra is None


def test_clean_positional_base_dir(tmp_path):
    args = options.parse_arguments([str(tmp_path)], require_coords=False)
    assert args.base_dir == str(tmp_path.resolve())


def test_coords_required_without_ra_dec(tmp_path):
    with pytest.raises(SystemExit):
        options.parse_arguments(['--base-dir', str(tmp_path)])


def test_download_flag_sets_rawdata(tmp_path):
    args = options.parse_arguments([
        '--base-dir', str(tmp_path),
        '--ra', RA_SEX, '--dec', DEC_SEX,
        '--download',
    ])
    assert args.download is True
    assert args.download_dir == os.path.join(str(tmp_path.resolve()), 'rawdata')


def test_filter_table_channel_and_date():
    table = Table({
        'modedisplayname': ['IRAC Map', 'IRAC Map', 'MIPS Phot'],
        'wavelength': ['IRAC 4.5um', 'IRAC 3.6um', 'IRAC 4.5um'],
        'scet': ['2017-09-29 00:00:00', '2017-09-29 00:00:00',
                 '2017-09-29 00:00:00'],
        'externalname': ['a_bcd.fits', 'b_bcd.fits', 'c_bcd.fits'],
    })
    ch2 = download.filter_table(table, 'ch2')
    assert len(ch2) == 1
    assert ch2['externalname'][0] == 'a_bcd.fits'
    none = download.filter_table(table, 'ch2', date_range=[59000.0, 59100.0])
    assert len(none) == 0


def test_flatten_rawdata_lifts_nested_fits(tmp_path):
    raw = tmp_path / 'rawdata'
    nested = raw / 'r123' / 'ch2'
    nested.mkdir(parents=True)
    src = nested / 'frame_cbcd.fits'
    src.write_bytes(b'fits')
    moved = download.flatten_rawdata(str(raw), ['cbcd'])
    dest = raw / 'frame_cbcd.fits'
    assert dest.is_file()
    assert not src.exists()
    assert os.path.abspath(moved[0]) == os.path.abspath(str(dest))


def test_dest_name_replaces_bcd_suffix():
    assert download.dest_name('SPITZER_I2_1_bcd.fits', 'cbcd') == (
        'SPITZER_I2_1_cbcd.fits')
    assert download.dest_name('SPITZER_I2_1_bcd.fits', 'bimsk') == (
        'SPITZER_I2_1_bimsk.fits')
    assert download.dest_name(
        'r1/ch1/bcd/SPITZER_I1_1_bcd.fits', 'cbcd') == (
        'SPITZER_I1_1_cbcd.fits')


def _tan_header(crval1, crval2, naxis=256, cdelt=-0.000333):
    header = fits.Header()
    header['NAXIS'] = 2
    header['NAXIS1'] = naxis
    header['NAXIS2'] = naxis
    header['CRPIX1'] = (naxis + 1) / 2.0
    header['CRPIX2'] = (naxis + 1) / 2.0
    header['CRVAL1'] = crval1
    header['CRVAL2'] = crval2
    header['CTYPE1'] = 'RA---TAN'
    header['CTYPE2'] = 'DEC--TAN'
    header['CDELT1'] = cdelt
    header['CDELT2'] = abs(cdelt)
    return header


def test_target_on_chip_center_and_off_field():
    header = _tan_header(float(RA_DEG), float(DEC_DEG))
    assert frames.target_on_chip(header, float(RA_DEG), float(DEC_DEG))
    assert not frames.target_on_chip(header, float(RA_DEG) + 0.2,
                                     float(DEC_DEG))


def test_catalog_row_on_target_uses_sha_wcs():
    header = _tan_header(float(RA_DEG), float(DEC_DEG))
    row = Table({
        'naxis1': [header['NAXIS1']],
        'naxis2': [header['NAXIS2']],
        'crpix1': [header['CRPIX1']],
        'crpix2': [header['CRPIX2']],
        'crval1': [header['CRVAL1']],
        'crval2': [header['CRVAL2']],
        'ctype1': [header['CTYPE1']],
        'ctype2': [header['CTYPE2']],
        'cdelt1': [header['CDELT1']],
        'cdelt2': [header['CDELT2']],
        'crota2': [0.0],
    })[0]
    assert frames.catalog_row_on_target(row, float(RA_DEG), float(DEC_DEG))
    assert not frames.catalog_row_on_target(
        row, float(RA_DEG) + 0.2, float(DEC_DEG), margin=0.0)


def test_keep_on_target_files_deletes_off_chip_trio(tmp_path):
    raw = tmp_path / 'rawdata'
    raw.mkdir()
    on_header = _tan_header(float(RA_DEG), float(DEC_DEG))
    off_header = _tan_header(float(RA_DEG) + 0.2, float(DEC_DEG))
    data = np.ones((8, 8), dtype=np.float32)
    paths = []
    for stem, header in (('on', on_header), ('off', off_header)):
        header['NAXIS1'] = 8
        header['NAXIS2'] = 8
        header['CRPIX1'] = 4.5
        header['CRPIX2'] = 4.5
        for suffix in ('cbcd', 'cbunc', 'bimsk'):
            path = raw / '{0}_{1}.fits'.format(stem, suffix)
            fits.PrimaryHDU(data, header=header).writeto(path)
            paths.append(str(path))
    coord = SkyCoord(float(RA_DEG), float(DEC_DEG), unit=u.deg)
    kept = download.keep_on_target_files(paths, coord)
    assert any(p.endswith('on_cbcd.fits') for p in kept)
    assert (raw / 'on_cbcd.fits').is_file()
    assert (raw / 'on_cbunc.fits').is_file()
    assert (raw / 'on_bimsk.fits').is_file()
    assert not (raw / 'off_cbcd.fits').exists()
    assert not (raw / 'off_cbunc.fits').exists()
    assert not (raw / 'off_bimsk.fits').exists()


def test_ibe_url_swaps_bcd_suffix():
    row = Table({
        'heritagefilename': [
            '/sha/archive/proc/IRAC046200/r64689152/ch1/bcd/'
            'SPITZER_I1_64689152_0000_0000_1_bcd.fits'],
        'externalname': [
            'r64689152/ch1/bcd/SPITZER_I1_64689152_0000_0000_1_bcd.fits'],
    })[0]
    url = download.ibe_url(row, 'cbcd')
    assert url.endswith('SPITZER_I1_64689152_0000_0000_1_cbcd.fits')
    assert url.startswith(download.IBE_DATA_URI)


def _write_irac_triplet(rawdir, mjd=58025.0):
    os.makedirs(rawdir, exist_ok=True)
    data = np.ones((8, 8), dtype=np.float32)
    for suffix in ('cbcd', 'cbunc', 'bimsk'):
        path = os.path.join(rawdir, 'frame_{0}.fits'.format(suffix))
        hdu = fits.PrimaryHDU(data)
        hdu.header['OBJECT'] = 'TEST'
        hdu.header['MJD_OBS'] = mjd
        hdu.header['CHNLNUM'] = '2'
        hdu.header['BUNIT'] = 'MJy/sr'
        hdu.header['CD1_1'] = -0.000333
        hdu.header['CD1_2'] = 0.0
        hdu.writeto(path, overwrite=True)


def test_download_and_organize_writes_ch1_epoch_layout(tmp_path, monkeypatch):
    def fake_download(coord, outdir='./', filetypes=None, channel='ch1',
                      size=0.25, clobber=False, date_range=None,
                      max_workers=4):
        os.makedirs(outdir, exist_ok=True)
        data = np.ones((8, 8), dtype=np.float32)
        for suffix in ('cbcd', 'cbunc', 'bimsk'):
            path = os.path.join(outdir, 'frame_{0}.fits'.format(suffix))
            hdu = fits.PrimaryHDU(data)
            hdu.header['OBJECT'] = 'TEST'
            hdu.header['MJD_OBS'] = 58025.0
            hdu.header['CHNLNUM'] = '1'
            hdu.header['BUNIT'] = 'MJy/sr'
            hdu.header['CD1_1'] = -0.000333
            hdu.header['CD1_2'] = 0.0
            hdu.writeto(path, overwrite=True)
        return [os.path.join(outdir, 'frame_cbcd.fits')]

    monkeypatch.setattr(download, 'download_from_coord', fake_download)
    args = options.parse_arguments([
        '--base-dir', str(tmp_path),
        '--ra', RA_SEX, '--dec', DEC_SEX,
        '--band', 'ch1', '--object', 'AT2017gfo',
    ])
    download.download_and_organize(args)
    epoch = tmp_path / 'ut170929' / 'ch1'
    assert (epoch / 'frame_cbcd.fits').is_file()
    assert (epoch / 'frame_cbunc.fits').is_file()
    assert (epoch / 'frame_bimsk.fits').is_file()


def test_download_and_organize_writes_epoch_layout(tmp_path, monkeypatch):
    def fake_download(coord, outdir='./', filetypes=None, channel='ch1',
                      size=0.25, clobber=False, date_range=None,
                      max_workers=4):
        _write_irac_triplet(outdir)
        return [os.path.join(outdir, 'frame_cbcd.fits')]

    monkeypatch.setattr(download, 'download_from_coord', fake_download)
    args = options.parse_arguments([
        '--base-dir', str(tmp_path),
        '--ra', RA_SEX, '--dec', DEC_SEX,
        '--band', 'ch2', '--object', 'AT2017gfo',
    ])
    download.download_and_organize(args)
    epoch = tmp_path / 'ut170929' / 'ch2'
    assert (epoch / 'frame_cbcd.fits').is_file()
    assert (epoch / 'frame_cbunc.fits').is_file()
    assert (epoch / 'frame_bimsk.fits').is_file()


def test_download_skip_sort_leaves_rawdata(tmp_path, monkeypatch):
    def fake_download(coord, outdir='./', filetypes=None, channel='ch1',
                      size=0.25, clobber=False, date_range=None,
                      max_workers=4):
        _write_irac_triplet(outdir)
        return []

    monkeypatch.setattr(download, 'download_from_coord', fake_download)
    args = options.parse_arguments([
        '--base-dir', str(tmp_path),
        '--ra', RA_SEX, '--dec', DEC_SEX,
        '--band', 'ch2', '--skip-sort',
    ])
    download.download_and_organize(args)
    assert (tmp_path / 'rawdata' / 'frame_cbcd.fits').is_file()
    assert not (tmp_path / 'ut170929').exists()


def test_clean_removes_rawdata_and_epochs(tmp_path):
    raw = tmp_path / 'rawdata'
    raw.mkdir()
    (raw / 'x.fits').write_text('x')
    epoch = tmp_path / 'ut170929' / 'ch2'
    epoch.mkdir(parents=True)
    (tmp_path / 'fmphot.yaml').write_text('target: {}\n')
    clean_script.clean_dirs(str(tmp_path))
    assert not raw.exists()
    assert not (tmp_path / 'ut170929').exists()
    assert not (tmp_path / 'fmphot.yaml').exists()


def test_download_spitzer_entry_point_is_registered():
    from importlib.metadata import entry_points
    eps = entry_points()
    if hasattr(eps, 'select'):
        scripts = {e.name: e.value for e in eps.select(group='console_scripts')}
    else:
        scripts = {e.name: e.value for e in eps.get('console_scripts', [])}
    assert scripts.get('download_spitzer') == 'fmphot.scripts.download:main'
    assert scripts.get('fmphot-download') == 'fmphot.scripts.download:main'


def test_shared_parser_has_same_flags():
    import argparse
    parser = argparse.ArgumentParser()
    options.add_common_arguments(parser)
    dests = {action.dest for action in parser._actions}
    for name in ('base_dir', 'ra_opt', 'dec_opt', 'download', 'search_radius',
                 'band', 'object', 'skip_sort', 'instrument'):
        assert name in dests
