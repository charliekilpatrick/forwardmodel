"""YAML run config replaces the old photometry.param placeholders."""
from pathlib import Path

from fmphot.common.config import (
    CONFIG_NAME, INSTRUMENT_DEFAULTS, build_run_config, find_run_config,
    flatten_settings, settings_from_file, write_run_config)
from fmphot.analysis.photometry.fit import read_paramfile


def _tiny_run(**kwargs):
    args = dict(
        images=['/tmp/a_merged.fits', '/tmp/b_merged.fits'],
        epochs=[1, 0],
        psfs=['/tmp/psf.fits', '/tmp/psf.fits'],
        ra=197.45, dec=-23.38, base_dir='/tmp/run',
        instrument='irac', band='ch2', n_cpu=8, n_iter=3,
        patch=127, prf_version=5, sci_err_scale=20.0,
    )
    args.update(kwargs)
    return build_run_config(**args)


def test_yaml_omits_redundant_instrument_flags():
    cfg = _tiny_run()
    text = str(cfg)
    for key in ('sciext', 'renormpsf', 'fitSNoffset', 'n_gal', 'gal_type',
                'okaydqs', 'pixel_area_map', 'bad_pixel_list'):
        assert key not in cfg
        assert key not in cfg['model']
        assert key not in cfg['run']
    assert cfg['target']['ra'] == 197.45
    assert cfg['model']['patch'] == 127
    assert cfg['model']['oversample'] == 5
    assert cfg['run']['n_cpu'] == 8
    assert cfg['errscale'] == [20.0, 1.0]


def test_flatten_fills_instrument_defaults():
    settings = flatten_settings(_tiny_run())
    defaults = INSTRUMENT_DEFAULTS['irac']
    for key, value in defaults.items():
        assert settings[key] == value
    assert settings['patch'] == 127
    assert settings['splineradius'] == settings['splineradius']
    assert settings['n_cpu'] == 8
    assert settings['images'][0].endswith('a_merged.fits')
    assert settings['pixel_area_map']
    assert settings['bad_pixel_list']


def test_write_and_reload_roundtrip(tmp_path):
    path = write_run_config(
        str(tmp_path),
        images=['/tmp/a.fits'], epochs=[0], psfs=['/tmp/p.fits'],
        ra=1.0, dec=-2.0, instrument='irac', band='ch2',
        patch=35, n_cpu=2, n_iter=1, prf_version=5)
    assert Path(path).name == CONFIG_NAME
    settings = settings_from_file(path)
    assert settings['RA0'] == 1.0
    assert settings['Dec0'] == -2.0
    assert settings['patch'] == 35
    assert settings['n_iter'] == 1
    assert read_paramfile(path)['patch'] == 35


def test_legacy_paramfile_still_loads(tmp_path):
    legacy = tmp_path / 'paramfile.txt'
    legacy.write_text(
        'patch 35\n'
        'images ["/tmp/a.fits"]\n'
        'epochs [0]\n'
        'psfs ["/tmp/p.fits"]\n'
        'RA0 1.25\n'
        'Dec0 -3.5\n'
        'n_cpu 4\n'
    )
    settings = settings_from_file(str(legacy))
    assert settings['patch'] == 35
    assert settings['RA0'] == 1.25
    assert settings['images'] == ['/tmp/a.fits']


def test_find_run_config_prefers_yaml(tmp_path):
    (tmp_path / 'paramfile.txt').write_text('patch 35\n')
    yaml_path = tmp_path / CONFIG_NAME
    yaml_path.write_text('target: {ra: 1.0, dec: 2.0}\n')
    assert find_run_config(str(tmp_path)) == str(yaml_path)


def test_subtract_radius_sets_odd_patch():
    cfg = _tiny_run(patch=None, subtract_radius=75)
    assert cfg['model']['patch'] == 127
    assert cfg['model']['freeze_galaxy_on_templates'] is True
    assert 28 <= cfg['model']['spline_radius'] <= 40


def test_host_prf_fields_roundtrip(tmp_path):
    path = write_run_config(
        str(tmp_path),
        images=['/tmp/a.fits'], epochs=[0], psfs=['/tmp/p.fits'],
        ra=197.45, dec=-23.38, instrument='irac', band='ch2',
        patch=35, n_cpu=2, n_iter=2, prf_version=5,
        fit_host_prfs=True, max_host_prfs=8,
        nucleus_ra=197.44870833, nucleus_dec=-23.384025)
    settings = settings_from_file(path)
    assert settings['fit_host_prfs'] == 1
    assert settings['max_host_prfs'] == 8
    assert abs(settings['nucleus_ra'] - 197.44870833) < 1e-8
    assert abs(settings['nucleus_dec'] + 23.384025) < 1e-8
