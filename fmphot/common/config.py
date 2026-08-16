"""YAML run configuration for photometry.

The old photometry.param file repeated CLI arguments and unused flags
behind QQQQQ-style placeholders. A run now writes ``fmphot.yaml`` with
only values that vary. Instrument defaults live here, not in a template.
"""
from __future__ import annotations

from pathlib import Path

import yaml
from astropy.io import fits

from fmphot.common import options
from fmphot.data import (
    bad_pixel_list_path,
    get_nircam_psf,
    get_prf,
    materialize_pixel_area_map,
)

CONFIG_NAME = 'fmphot.yaml'

# Flags that never change for a given instrument and are not CLI options.
INSTRUMENT_DEFAULTS = {
    'irac': {
        'sciext': 1,
        'errext': 2,
        'dqext': 3,
        'okaydqs': [0],
        'maskdqs': [32],
        'renormpsf': 0,
        'psf_has_pix': 1,
        'fitSNoffset': 0,
        'fixmodelfromrefs': 0,
        'use_DQ_list': 1,
        'n_gal': 0,
        'gal_type': '2D',
        'SN_centroid_prior_arcsec': 0.3,
        'apodize': 1,
        'iterative_centroid': 1,
        'freeze_galaxy_on_templates': 1,
    },
    'nircam': {
        'sciext': 1,
        'errext': 2,
        'dqext': 3,
        'okaydqs': [0],
        'maskdqs': [32],
        'renormpsf': 0,
        'psf_has_pix': 1,
        'fitSNoffset': 0,
        'fixmodelfromrefs': 0,
        'use_DQ_list': 1,
        'n_gal': 0,
        'gal_type': '2D',
        'SN_centroid_prior_arcsec': 10,
        'apodize': 0,
        'iterative_centroid': 0,
        'freeze_galaxy_on_templates': 0,
    },
}


def _as_int(value, default=0):
    """Coerce YAML bools/None to 0/1 integers used by the fitter.

    Parameters
    ----------
    value : object
        YAML value.
    default : int, optional
        Value used when ``value`` is False or None.

    Returns
    -------
    int
        Integer flag.
    """
    if value is True:
        return 1
    if value is False or value is None:
        return int(default)
    return int(value)


def _prf_oversample(instrument, band, prf_version):
    """Read ``OVRSAMPL`` from the packaged PRF/PSF header.

    Parameters
    ----------
    instrument : {'irac', 'nircam'}
        Instrument name.
    band : str
        IRAC channel or NIRCam filter.
    prf_version : int
        IRAC PRF version (ignored for NIRCam).

    Returns
    -------
    int
        Oversampling factor.

    Raises
    ------
    ValueError
        If the FITS header has no ``OVRSAMPL``.
    """
    if instrument == 'nircam':
        path = get_nircam_psf(band)
    else:
        path = get_prf(band, prf_version)
    header = fits.getheader(path)
    if 'OVRSAMPL' not in header:
        raise ValueError('OVRSAMPL missing from {0}'.format(path))
    return int(header['OVRSAMPL'])


def build_run_config(
        images, epochs, psfs, ra, dec, base_dir,
        instrument='irac', band='ch2', n_cpu=32, n_iter=2,
        patch=None, subtract_radius=None, ra_offset=0.0, dec_offset=0.0,
        oversample=None, spline_radius=None, spline_pixel_scale=None,
        galaxy_fit_nmax=0, errscale=None, sci_err_scale=20.0,
        apodize=None, iterative_centroid=None, prf_version=5,
        freeze_galaxy_on_templates=None, fit_host_prfs=False,
        max_host_prfs=15, nucleus_ra=None, nucleus_dec=None):
    """Assemble the nested YAML document from pipeline arguments.

    Parameters
    ----------
    images : list of str
        Per-frame science FITS paths.
    epochs : list of int
        Epoch index per frame (0 = template, >0 = science).
    psfs : list of str
        Per-frame PRF/PSF paths.
    ra, dec : float
        Target coordinates in degrees.
    base_dir : str
        Reduction root written into the config.
    instrument : {'irac', 'nircam'}, optional
        Instrument defaults to apply.
    band : str, optional
        Channel or filter name.
    n_cpu, n_iter : int, optional
        Worker count and outer-loop iterations.
    patch : int, optional
        Odd stamp size in native pixels.
    subtract_radius : float, optional
        Half-width in arcsec used to derive ``patch`` for IRAC.
    ra_offset, dec_offset : float, optional
        SN offset from the target (degrees).
    oversample, spline_radius, spline_pixel_scale : optional
        Model sampling; derived from the PRF/stamp when omitted.
    galaxy_fit_nmax : int, optional
        Max frames in the dense galaxy Jacobian (0 = auto).
    errscale : list of float, optional
        Per-frame error scale. Science frames default to ``sci_err_scale``.
    sci_err_scale : float, optional
        Error inflation on science frames.
    apodize, iterative_centroid, freeze_galaxy_on_templates : optional
        Model flags; instrument defaults are used when omitted.
    prf_version : int, optional
        Packaged IRAC PRF version.
    fit_host_prfs : bool, optional
        Detect leftover host PRFs on the template residual.
        Default is False.
    max_host_prfs : int, optional
        Catalog cap, including the nucleus. Default is 15.
    nucleus_ra, nucleus_dec : float or None, optional
        Host-nucleus degrees. ``None`` omits them from the YAML.

    Returns
    -------
    dict
        Nested document for ``fmphot.yaml``.
    """
    instrument = str(instrument).lower()
    images = [str(path) for path in images]
    epochs = [int(ep) for ep in epochs]
    psfs = [str(path) for path in psfs]
    if len(images) != len(epochs) or len(images) != len(psfs):
        raise ValueError('images, epochs, and psfs must have the same length')

    if errscale is None:
        errscale = [float(sci_err_scale) if ep > 0 else 1.0 for ep in epochs]
    else:
        errscale = [float(val) for val in errscale]

    if patch is None and subtract_radius and instrument == 'irac':
        patch = options.stamp_from_subtract_radius(subtract_radius)
    if patch is None:
        patch = 1001
    patch = int(patch)
    if patch % 2 == 0:
        patch += 1

    if oversample is None:
        oversample = _prf_oversample(instrument, band, prf_version)

    if instrument == 'irac':
        if spline_radius is None or spline_pixel_scale is None:
            derived_r, derived_s = options.irac_spline_params(patch)
            if spline_radius is None:
                spline_radius = derived_r
            if spline_pixel_scale is None:
                spline_pixel_scale = derived_s
    else:
        if spline_radius is None:
            spline_radius = int(patch // 2)
        if spline_pixel_scale is None:
            spline_pixel_scale = 0.00000861111

    defaults = INSTRUMENT_DEFAULTS[instrument]
    if apodize is None:
        apodize = defaults['apodize']
    if iterative_centroid is None:
        iterative_centroid = defaults['iterative_centroid']
    if freeze_galaxy_on_templates is None:
        freeze_galaxy_on_templates = defaults.get(
            'freeze_galaxy_on_templates', instrument == 'irac')

    return {
        'target': {
            'ra': float(ra),
            'dec': float(dec),
            'ra_offset': float(ra_offset),
            'dec_offset': float(dec_offset),
            **({} if nucleus_ra is None or nucleus_dec is None else {
                'nucleus_ra': float(nucleus_ra),
                'nucleus_dec': float(nucleus_dec),
            }),
        },
        'run': {
            'base_dir': str(base_dir),
            'instrument': instrument,
            'band': str(band),
            'prf_version': int(prf_version),
            'n_cpu': int(n_cpu),
            'n_iter': int(n_iter),
        },
        'model': {
            'patch': int(patch),
            'oversample': int(oversample),
            'spline_radius': int(spline_radius),
            'spline_pixel_scale': float(spline_pixel_scale),
            'galaxy_fit_nmax': int(galaxy_fit_nmax or 0),
            'apodize': bool(apodize),
            'iterative_centroid': bool(iterative_centroid),
            'freeze_galaxy_on_templates': bool(freeze_galaxy_on_templates),
            'fit_host_prfs': bool(fit_host_prfs),
            'max_host_prfs': int(max_host_prfs),
        },
        'images': images,
        'epochs': epochs,
        'psfs': psfs,
        'errscale': errscale,
    }


def flatten_settings(cfg):
    """Turn a YAML document into the flat dict the fitter expects.

    Parameters
    ----------
    cfg : dict
        Nested run config from :func:`build_run_config`.

    Returns
    -------
    dict
        Flat settings including instrument defaults and calibration paths.
    """
    instrument = str(cfg.get('run', {}).get('instrument', 'irac')).lower()
    settings = dict(INSTRUMENT_DEFAULTS[instrument])
    target = cfg.get('target', {})
    run = cfg.get('run', {})
    model = cfg.get('model', {})

    settings['RA0'] = target['ra']
    settings['Dec0'] = target['dec']
    settings['sndRA_offset'] = float(target.get('ra_offset', 0.0))
    settings['sndDec_offset'] = float(target.get('dec_offset', 0.0))
    settings['base_dir'] = run['base_dir']
    settings['n_cpu'] = int(run.get('n_cpu', 4))
    settings['n_iter'] = int(run.get('n_iter', 2))
    settings['patch'] = int(model['patch'])
    settings['oversample'] = int(model['oversample'])
    settings['splineradius'] = int(model['spline_radius'])
    settings['splinepixelscale'] = float(model['spline_pixel_scale'])
    settings['galaxy_fit_nmax'] = int(model.get('galaxy_fit_nmax', 0) or 0)
    settings['apodize'] = _as_int(model.get('apodize'), settings['apodize'])
    settings['iterative_centroid'] = _as_int(
        model.get('iterative_centroid'), settings['iterative_centroid'])
    settings['freeze_galaxy_on_templates'] = _as_int(
        model.get('freeze_galaxy_on_templates'),
        settings.get('freeze_galaxy_on_templates', 1))
    settings['fit_host_prfs'] = _as_int(model.get('fit_host_prfs'), 0)
    settings['max_host_prfs'] = int(model.get('max_host_prfs', 15) or 15)
    if 'nucleus_ra' in target and 'nucleus_dec' in target:
        settings['nucleus_ra'] = float(target['nucleus_ra'])
        settings['nucleus_dec'] = float(target['nucleus_dec'])
    settings['images'] = list(cfg['images'])
    settings['epochs'] = list(cfg['epochs'])
    settings['psfs'] = list(cfg['psfs'])
    settings['errscale'] = list(cfg['errscale'])
    settings['pixel_area_map'] = materialize_pixel_area_map()
    settings['bad_pixel_list'] = bad_pixel_list_path()
    return settings


def _load_legacy_paramfile(path):
    """Parse a space-separated ``paramfile.txt``.

    Parameters
    ----------
    path : str or path-like
        Legacy parameter file.

    Returns
    -------
    dict
        Key/value settings (values are ``eval``'d).
    """
    settings = {}
    with open(path) as handle:
        for line in handle:
            parsed = line.split('#')[0].split(None, 1)
            if len(parsed) < 2:
                continue
            settings[parsed[0]] = eval(parsed[1], {'__builtins__': {}})
    return settings


def load_run_config(path):
    """Load ``fmphot.yaml`` or a legacy ``paramfile.txt``.

    Parameters
    ----------
    path : str or path-like
        Config file.

    Returns
    -------
    dict
        Nested YAML document or flat legacy settings.
    """
    path = Path(path)
    if path.suffix.lower() in ('.yaml', '.yml'):
        with open(path) as handle:
            return yaml.safe_load(handle)
    return _load_legacy_paramfile(path)


def is_legacy_settings(raw):
    """Return True if ``raw`` is a flat legacy paramfile dict.

    Parameters
    ----------
    raw : object
        Loaded config.

    Returns
    -------
    bool
        True when the document has ``images`` but no ``target`` block.
    """
    return isinstance(raw, dict) and 'images' in raw and 'target' not in raw


def settings_from_file(path):
    """Settings dict for photometry and stacking, YAML or legacy.

    Parameters
    ----------
    path : str or path-like
        ``fmphot.yaml`` or ``paramfile.txt``.

    Returns
    -------
    dict
        Flat fitter settings.
    """
    raw = load_run_config(path)
    if is_legacy_settings(raw):
        return raw
    return flatten_settings(raw)


def write_run_config(base_dir, **kwargs):
    """Build, write ``<base_dir>/fmphot.yaml``, and return that path.

    Parameters
    ----------
    base_dir : str
        Reduction root.
    **kwargs
        Forwarded to :func:`build_run_config`.

    Returns
    -------
    str
        Path of the written YAML file.
    """
    cfg = build_run_config(base_dir=base_dir, **kwargs)
    path = Path(base_dir) / CONFIG_NAME
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'w') as handle:
        yaml.safe_dump(cfg, handle, sort_keys=False, default_flow_style=None)
    return str(path)


def find_run_config(base_dir):
    """Locate ``fmphot.yaml``, ``fmphot.yml``, or ``paramfile.txt``.

    Parameters
    ----------
    base_dir : str
        Reduction root.

    Returns
    -------
    str
        Existing config path, or the default YAML path if none exists.
    """
    for name in (CONFIG_NAME, 'fmphot.yml', 'paramfile.txt'):
        path = Path(base_dir) / name
        if path.is_file():
            return str(path)
    return str(Path(base_dir) / CONFIG_NAME)
