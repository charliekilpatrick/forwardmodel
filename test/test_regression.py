"""Regression tests for errors that have already stopped a reduction.

Add a test here whenever a new failure appears, exercising the production
function that crashed rather than a copy of its formula.
"""
import builtins
import os

import numpy as np
import pytest
from astropy.io import fits


def test_okay_dq_zero_does_not_overflow_uint8():
    """NumPy 2: bitwise_and(uint8, ~0) raises; okaydqs=[0] is the IRAC default."""
    dq = np.array([[0, 1], [32, 255]], dtype=np.uint8)
    with pytest.raises((OverflowError, TypeError, ValueError)):
        np.bitwise_and(dq, ~0)
    from fmphot.analysis.photometry.fit import apply_okay_dqs
    out = apply_okay_dqs(dq, [0])
    assert out.dtype == np.uint8
    assert np.array_equal(out, dq)
    cleared = apply_okay_dqs(dq, [32])
    assert cleared[1, 0] == 0
    assert cleared[0, 1] == 1


def test_stamp_ij_matches_world2pix():
    from astropy.wcs import WCS
    from fmphot.analysis.photometry.fit import stamp_ij_from_sky

    w = WCS(naxis=2)
    w.wcs.crval = [197.45, -23.38]
    w.wcs.crpix = [128.0, 128.0]
    w.wcs.cdelt = [-0.000333, 0.000333]
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    pix_xy = np.array([128.0, 128.0])
    i, j = stamp_ij_from_sky(197.45, -23.38, w, pix_xy, 127)
    assert abs(i - 63.0) < 1e-6
    assert abs(j - 63.0) < 1e-6
    from fmphot.analysis.photometry.fit import stamp_ij_to_sky
    ra, dec = stamp_ij_to_sky(i, j, w, pix_xy, 127)
    assert abs(ra - 197.45) < 1e-8
    assert abs(dec + 23.38) < 1e-8


def test_numpy_max_two_scalars_raises_axiserror():
    """Document the NumPy 2 failure mode: max(n, model_shape) is an axis."""
    with pytest.raises(np.exceptions.AxisError):
        np.max(256, 635)


def test_star_import_modules_keep_builtin_max_min():
    from fmphot.analysis.photometry import fit, optimizer
    from fmphot.analysis.subtractions import insert, setup
    for mod in (fit, optimizer, insert, setup):
        assert mod.max is builtins.max, '%s.max is numpy.max' % mod.__name__
        assert mod.min is builtins.min, '%s.min is numpy.min' % mod.__name__


def test_fft_padsize_large_irac_patch():
    """Linear-convolution pad: 256 PRF + 635 model needs 891, then 900."""
    from fmphot.analysis.photometry.fit import (
        fft_padsize, odd_extent, _is_five_smooth)
    assert fft_padsize((256, 256), 127 * 5) == 900
    assert fft_padsize((256, 256), 35 * 5) == 432
    assert _is_five_smooth(900)
    assert not _is_five_smooth(891)
    assert odd_extent(256) == 257
    assert odd_extent(255) == 255


def test_get_psfs_does_not_raise_for_127_patch(tmp_path):
    from fmphot.analysis.photometry.fit import get_PSFs

    psf = np.zeros((17, 17), dtype=np.float64)
    psf[8, 8] = 1.0
    psf_path = str(tmp_path / 'psf.fits')
    fits.writeto(psf_path, psf)

    settings = {
        'psfs': [psf_path],
        'patch': 127,
        'oversample': 5,
        'base_dir': str(tmp_path),
        'psf_has_pix': 1,
    }
    all_data = get_PSFs(settings)
    assert settings['padsize'] == 675
    assert psf_path in all_data['psf_FFTs']
    assert all_data['psf_FFTs'][psf_path].shape == (675, 338)
    assert all_data['psf_subpixelized'][psf_path].shape == (17, 17)


def test_choose_galaxy_fit_indices_uses_all_templates():
    from fmphot.analysis.photometry.fit import (
        choose_galaxy_fit_indices, galaxy_fit_batches)

    n_img = 1864
    epochs = np.zeros(n_img, dtype=int)
    epochs[:932] = 0
    epochs[932:1398] = 1
    epochs[1398:] = 2
    settings = {
        'epochs': epochs,
        'galaxy_fit_nmax': 0,
        'n_coeff': 793,
        'n_epoch': 2,
        'n_img': n_img,
        'patch': 127,
        'freeze_galaxy_on_templates': 1,
    }
    idx = choose_galaxy_fit_indices(settings)
    assert idx == list(range(932))
    mixed = choose_galaxy_fit_indices(settings, templates_only=False)
    assert mixed == list(range(n_img))
    settings['galaxy_fit_nmax'] = 20
    capped = choose_galaxy_fit_indices(settings)
    assert len(capped) == 20
    assert all(epochs[i] == 0 for i in capped)

    settings['galaxy_fit_nmax'] = 0
    batches = galaxy_fit_batches(idx, settings, max_gb=12.0)
    flat = [i for batch in batches for i in batch]
    assert flat == idx
    assert len(batches) > 1
    from fmphot.analysis.photometry.fit import _estimate_jacobian_gb
    n_prior = 2 * n_img
    for batch in batches:
        gb = _estimate_jacobian_gb(len(batch) * 127 ** 2 + n_prior, 793)
        assert gb <= 12.0 + 1e-6


def test_residual_patch_mismatch_refuses_stale_35px(tmp_path):
    from fmphot.analysis.subtractions.insert import _check_residual_patch

    fits.writeto(str(tmp_path / 'residuals.fits'),
                 np.zeros((4, 35, 35), dtype=np.float32))
    with pytest.raises(ValueError, match='stale residuals'):
        _check_residual_patch(str(tmp_path), {'patch': 127})


def test_residual_patch_missing_file(tmp_path):
    from fmphot.analysis.subtractions.insert import _check_residual_patch

    with pytest.raises(FileNotFoundError, match='residuals.fits'):
        _check_residual_patch(str(tmp_path), {'patch': 127})


def test_residual_patch_accepts_matching_size(tmp_path):
    from fmphot.analysis.subtractions.insert import _check_residual_patch

    fits.writeto(str(tmp_path / 'residuals.fits'),
                 np.zeros((4, 127, 127), dtype=np.float32))
    _check_residual_patch(str(tmp_path), {'patch': 127})


def test_pipeline_aborts_after_failed_photometry():
    from fmphot.scripts.pipeline import abort_if_photometry_failed

    abort_if_photometry_failed(0)
    with pytest.raises(SystemExit, match='stale residuals'):
        abort_if_photometry_failed(256)


def test_subtract_radius_75_is_127_not_35():
    from fmphot.common.options import (
        IRAC_PIXSCALE_ARCSEC, irac_spline_params, stamp_from_subtract_radius)

    stamp = stamp_from_subtract_radius(75)
    assert stamp == 127
    assert stamp % 2 == 1
    assert stamp * IRAC_PIXSCALE_ARCSEC >= 2 * 75
    assert stamp_from_subtract_radius(75) > 35
    radius, scale = irac_spline_params(stamp)
    assert 28 <= radius <= 40
    assert 1.7 <= scale * 3600.0 <= 2.4
    assert scale * (2 * radius + 1) < stamp * IRAC_PIXSCALE_ARCSEC / 3600.0 * 1.2
    coarse_r, coarse_s = irac_spline_params(stamp, node_arcsec=4.0,
                                            target_coeffs=900)
    assert coarse_r <= 22
    assert coarse_s * 3600.0 >= 3.5


def test_subtraction_setup_writes_yaml_not_placeholders():
    from fmphot.analysis.subtractions import setup as subtraction_setup
    from fmphot.common.config import write_run_config

    src = open(subtraction_setup.__file__).read()
    assert 'write_run_config' in src
    assert 'QQQQQ' not in src
    assert 'PSPSPS' not in src
    assert write_run_config is not None


def test_importing_new_phot_does_not_require_argv():
    from fmphot.analysis.photometry import fit as new_phot
    assert callable(new_phot.run_phot)
    assert callable(new_phot.get_PSFs)


def test_offstamp_sky_ignores_galaxy_in_stamp():
    from fmphot.analysis.photometry.fit import estimate_offstamp_sky

    sci = np.ones((64, 64), dtype=np.float64) * 0.01
    sci[20:41, 20:41] = 5.0
    sky = estimate_offstamp_sky(sci, [20, 41, 20, 41])
    assert abs(sky - 0.01) < 1e-6


def test_stamp_sky_ignores_bright_galaxy_pixels():
    from fmphot.analysis.photometry.fit import stamp_sky_from_faint_pixels

    sci = np.ones((21, 21), dtype=np.float64) * 0.02
    model = np.zeros((21, 21), dtype=np.float64)
    model[8:13, 8:13] = 4.0
    sci = sci + model
    invvar = np.ones((21, 21), dtype=np.float64)
    sky = stamp_sky_from_faint_pixels(sci, model, invvar, faint_frac=0.3)
    assert abs(sky - 0.02) < 0.01


def test_stack_pastes_stamp_on_zeros_not_raw_cbcd():
    from fmphot.analysis.subtractions.stack import _add_stamp, _stamp_slices

    data = np.ones((50, 50), dtype=np.float32) * 9.0
    stamp = np.arange(25, dtype=np.float32).reshape(5, 5)
    pixelrange = [10, 15, 20, 25]
    out = _add_stamp(data.copy(), stamp, pixelrange)
    assert np.allclose(out[10:15, 20:25], stamp)
    assert out[0, 0] == 9.0
    slices = _stamp_slices((50, 50), (5, 5), [8, 21, 8, 21])
    dst_i, dst_j, src_i, src_j = slices
    centered = np.zeros((50, 50), dtype=np.float32)
    centered[dst_i, dst_j] = stamp[src_i, src_j]
    assert centered[14, 14] == stamp[2, 2]


def test_circular_stamp_mask_inscribed_disk():
    from fmphot.analysis.photometry.fit import (
        _circular_stamp_mask as fit_mask)
    from fmphot.analysis.subtractions.stack import _circular_stamp_mask

    mask = _circular_stamp_mask(7)
    assert mask[3, 3]
    assert mask[3, 0]
    assert not mask[0, 0]
    assert np.array_equal(mask, fit_mask(7))


def test_apply_circular_apodize_zeros_corners_and_tapers():
    from fmphot.analysis.photometry.fit import _apply_circular_apodize

    n = 7
    inv = np.ones((n, n), dtype=np.float64)
    sci = np.ones((n, n), dtype=np.float64)
    inv0, sci0 = _apply_circular_apodize(inv, sci, {'apodize': 0})
    assert sci0[0, 0] == 0.0
    assert inv0[0, 0] == 0.0
    assert sci0[3, 3] == 1.0
    assert inv0[3, 3] == 1.0

    inv1, sci1 = _apply_circular_apodize(inv, sci, {'apodize': 1})
    assert sci1[0, 0] == 0.0
    assert inv1[0, 0] == 0.0
    assert inv1[3, 3] == pytest.approx(1.0)
    assert inv1[3, 0] < 1.0
    assert inv1[3, 0] > 0.0


def test_blank_mosaic_outside_fit_radius():
    from fmphot.analysis.subtractions.stack import (
        _blank_mosaic_outside_radius, _fit_radius_arcsec, make_output_wcs)

    assert _fit_radius_arcsec(127) == pytest.approx(76.2)
    wcs = make_output_wcs(180.0, 0.0, npix=51, pixscale=0.00016667)
    sci = np.ones((51, 51), dtype=np.float32)
    wht = np.ones((51, 51), dtype=np.float32)
    unc = np.ones((51, 51), dtype=np.float32)
    _blank_mosaic_outside_radius(sci, wht, unc, wcs, _fit_radius_arcsec(35))
    assert np.isfinite(sci[25, 25])
    assert np.isfinite(sci[25, 25 + 20])
    assert np.isnan(sci[0, 0])
    assert wht[0, 0] == 0.0
    assert np.isnan(unc[0, 0])


def test_prepare_frame_masks_unmodeled_stamp_corners(tmp_path):
    from fmphot.analysis.subtractions.stack import _prepare_frame

    ra0, dec0 = 180.0, 0.0
    n = 64
    path = str(tmp_path / 'cbcd.fits')
    hdu = fits.PrimaryHDU(np.ones((n, n), dtype=np.float32) * 9.0)
    hdu.header['CTYPE1'] = 'RA---TAN'
    hdu.header['CTYPE2'] = 'DEC--TAN'
    hdu.header['CRVAL1'] = ra0
    hdu.header['CRVAL2'] = dec0
    hdu.header['CRPIX1'] = 32.5
    hdu.header['CRPIX2'] = 32.5
    hdu.header['CDELT1'] = -1.2 / 3600.0
    hdu.header['CDELT2'] = 1.2 / 3600.0
    hdu.writeto(path)

    stamp = np.ones((7, 7), dtype=np.float32)
    data, inwcs, weight, header = _prepare_frame(
        'unused.fits', path, stamp, ra0, dec0, 7)
    assert data[0, 0] == 0.0
    # CRPIX 32.5 → rounded FITS pixel 32 → 0-index center 31
    cy, cx = 31, 31
    assert data[cy, cx] == 1.0
    assert weight[cy, cx] == 1.0
    assert data[cy - 3, cx - 3] == 0.0
    assert weight[cy - 3, cx - 3] == 0.0
    assert data[cy, cx - 3] == 1.0


def test_spline_scan_annulus_rms_and_knee():
    from fmphot.analysis.photometry.spline_scan import (
        annulus_key, median_residual_stamp, recommend_node,
        residual_annulus_rms, split_train_holdout, stamp_radius_arcsec)

    radius = stamp_radius_arcsec(11, pixscale=1.0)
    assert radius[5, 5] == 0.0
    assert radius[5, 8] == 3.0
    resid = np.zeros((2, 11, 11), dtype=np.float64)
    resid[:, 5, 8] = 4.0
    inv = np.ones_like(resid)
    stats = residual_annulus_rms(resid, inv, pixscale=1.0,
                                 annuli=((0.0, 2.0), (2.0, 4.0)),
                                 prefix='holdout_')
    assert stats['holdout_n_pix'] == 2 * 11 * 11
    assert stats[annulus_key(0.0, 2.0, prefix='holdout_')] == 0.0
    assert stats[annulus_key(2.0, 4.0, prefix='holdout_')] > 0.0
    assert stats['holdout_chi2_per_pix_r8'] >= 0.0
    med = median_residual_stamp(resid, inv)
    assert med.shape == (11, 11)
    train, hold = split_train_holdout(48, 12)
    assert len(hold) == 12
    assert len(train) == 36
    assert not set(train) & set(hold)
    # Hold-out χ² rises at 1.2" (overfit); 2" is within 10% of the best
    rows = [
        {'node_arcsec': 4.0, 'holdout_chi2_per_pix_r8': 1.00, 'chi2_ratio': 0.2},
        {'node_arcsec': 2.0, 'holdout_chi2_per_pix_r8': 0.52, 'chi2_ratio': 0.2},
        {'node_arcsec': 1.7, 'holdout_chi2_per_pix_r8': 0.50, 'chi2_ratio': 0.2},
        {'node_arcsec': 1.2, 'holdout_chi2_per_pix_r8': 0.70, 'chi2_ratio': 0.2},
    ]
    assert recommend_node(rows) == 2.0
    stalled = [
        {'node_arcsec': 4.0, 'holdout_chi2_per_pix_r8': 5040, 'chi2_ratio': 1.0},
        {'node_arcsec': 2.0, 'holdout_chi2_per_pix_r8': 13470, 'chi2_ratio': 1.0},
    ]
    assert recommend_node(stalled) is None


def test_spline_scan_median_skies_ignore_masked_pixels():
    from fmphot.analysis.photometry.spline_scan import stamp_median_skies

    sci = [np.array([[1.0, 9.0], [1.0, 1.0]]),
           np.array([[4.0, 4.0], [0.0, 4.0]])]
    inv = [np.array([[1.0, 0.0], [1.0, 1.0]]),
           np.array([[1.0, 1.0], [0.0, 1.0]])]
    skies = stamp_median_skies(sci, inv, [0, 1])
    assert skies[0] == 1.0
    assert skies[1] == 4.0


def test_spline_scan_worker_init_binds_all_data():
    from fmphot.analysis.photometry import fit
    from fmphot.analysis.photometry.spline_scan import _init_scan_worker

    saved = getattr(fit, 'all_data', None)
    try:
        if hasattr(fit, 'all_data'):
            del fit.all_data
        _init_scan_worker({'n_img': 1}, {'scidata': [1]})
        assert fit.all_data['scidata'] == [1]
        assert fit.settings['n_img'] == 1
    finally:
        if saved is None:
            fit.all_data = {}
        else:
            fit.all_data = saved


def test_spline_scan_subsets_templates_and_sets_nodes():
    from fmphot.analysis.photometry.spline_scan import (
        apply_node_scale, subset_template_frames)

    settings = {
        'images': ['s1', 't1', 't2', 't3', 't4', 's2'],
        'epochs': [1, 0, 0, 0, 0, 2],
        'psfs': ['p'] * 6,
        'errscale': [1.0] * 6,
        'patch': 127,
    }
    subset, chosen = subset_template_frames(settings, 2)
    assert len(subset['images']) == 2
    assert all(settings['epochs'][i] == 0 for i in chosen)
    apply_node_scale(subset, 2.0)
    assert subset['n_coeff'] > 1000
    assert 1.8 < subset['splinepixelscale'] * 3600.0 < 2.3


def test_spline_scan_cli_rejects_production_outdir(tmp_path):
    from fmphot.scripts.spline_scan import main, parse_args

    args = parse_args(['--base-dir', '/data/x', '--nodes', '4', '2'])
    assert args.n_templates == 48
    assert args.n_holdout == 12
    assert args.nodes == [4.0, 2.0]
    with pytest.raises(SystemExit):
        main(['--base-dir', str(tmp_path), '--out-dir', str(tmp_path)])


def test_full_sub_detect_excludes_sn_keeps_nucleus():
    from fmphot.analysis.photometry.full_sub_test import (
        coord_degrees, detect_residual_sources, sky_sep_arcsec)

    class _Fit(object):
        settings = {'patch': 11}
        all_data = {}

    sn_ra, sn_dec = coord_degrees('13:09:48.082', '-23:22:53.28')
    nuc_ra, nuc_dec = coord_degrees('13:09:47.69', '-23:23:02.49')
    assert sky_sep_arcsec(sn_ra, sn_dec, nuc_ra, nuc_dec) > 8.0

    median = np.zeros((11, 11), dtype=np.float64)
    median[5, 5] = 4.0
    median[2, 8] = 3.0

    def _fake_sky(i_st, j_st, fit, frame_i):
        if abs(i_st - 5) < 0.5 and abs(j_st - 5) < 0.5:
            return sn_ra, sn_dec
        return nuc_ra + 0.01, nuc_dec

    import fmphot.analysis.photometry.full_sub_test as fst
    saved = fst.stamp_peak_to_sky
    fst.stamp_peak_to_sky = _fake_sky
    try:
        sources = detect_residual_sources(
            median, sn_ra, sn_dec, nuc_ra, nuc_dec, _Fit(), 0,
            max_sources=5, pixscale=1.22)
    finally:
        fst.stamp_peak_to_sky = saved
    assert sources[0]['name'] == 'NGC4993'
    assert all(sky_sep_arcsec(s['ra'], s['dec'], sn_ra, sn_dec) > 2.0
               for s in sources)
    from fmphot.analysis.photometry.full_sub_test import prune_weak_sources
    kept, amps = prune_weak_sources(
        [{'name': 'NGC4993'}, {'name': 'a'}, {'name': 'b'}],
        np.array([10.0, 0.01, 2.0]))
    assert [s['name'] for s in kept] == ['NGC4993', 'b']
    assert list(amps) == [10.0, 2.0]


def test_template_clean_diagnostics_and_cli(tmp_path):
    from fmphot.analysis.photometry.template_clean_test import (
        leftover_prf_amplitude, prf_weighted_correlation, pull_tail_fraction)
    from fmphot.scripts.template_clean_test import main, parse_args

    resid = np.zeros((5, 5), dtype=np.float64)
    psf = np.zeros((5, 5), dtype=np.float64)
    psf[2, 2] = 1.0
    resid[2, 2] = 2.0
    inv = np.ones((5, 5), dtype=np.float64)
    amp, sig = leftover_prf_amplitude(resid, inv, psf)
    assert abs(amp - 2.0) < 1e-12
    assert sig > 0
    assert abs(prf_weighted_correlation(resid, inv, psf) - 1.0) < 1e-12
    ortho = np.zeros((5, 5), dtype=np.float64)
    ortho[0, 0] = 1.0
    assert abs(prf_weighted_correlation(ortho, inv, psf)) < 1e-12
    frac, n_pix = pull_tail_fraction(resid * 0.0, inv)
    assert n_pix == 25
    assert frac == 0.0
    args = parse_args(['--base-dir', '/data/x'])
    assert args.n_templates == 12
    assert args.node_arcsec == 1.7
    with pytest.raises(SystemExit):
        main(['--base-dir', str(tmp_path), '--out-dir', str(tmp_path)])


def test_full_sub_cli_rejects_production_outdir(tmp_path):
    from fmphot.scripts.full_sub_test import main, parse_args

    args = parse_args(['--base-dir', '/data/x',
                       '--sn-dec', '-23:22:53.28'])
    assert args.n_templates == 32
    assert args.node_arcsec == 1.7
    assert args.sn_dec.startswith('-')
    with pytest.raises(SystemExit):
        main(['--base-dir', str(tmp_path), '--out-dir', str(tmp_path)])


def test_galaxy_stamp_adds_extra_sources():
    from fmphot.analysis.photometry import fit
    src = open(fit.__file__).read()
    assert 'def make_pixelized_PSF_at' in src
    assert '_extra_source_stamp' in src
    assert 'extra_sources' in src
    assert 'def fit_host_prfs' in src
    assert 'def broadcast_host_model' in src
    assert 'if settings.get("fit_host_prfs")' in src


def test_host_model_broadcast_and_target_radec():
    from fmphot.analysis.photometry import fit

    saved = dict(fit.settings) if isinstance(getattr(fit, 'settings', None), dict) else None
    fit.settings = {}
    try:
        pid = fit._apply_host_model((
            [{'name': 'NGC4993', 'ra': 1.0, 'dec': -2.0}],
            np.array([3.5])))
        assert pid == os.getpid()
        assert fit.settings['extra_sources'][0]['name'] == 'NGC4993'
        assert float(fit.settings['extra_ampl'][0]) == 3.5
        ra, dec = fit._target_radec({'RA0': 197.45, 'Dec0': -23.38})
        assert abs(ra - 197.45) < 1e-12
        ra, dec = fit._target_radec({
            'RA0': np.array([197.45, 197.45]),
            'Dec0': np.array([-23.38, -23.38]),
        })
        assert abs(dec + 23.38) < 1e-12
        assert fit.broadcast_host_model([], np.zeros(0)) == 0
    finally:
        if saved is not None:
            fit.settings = saved


def test_fit_host_prfs_cli_parses_nucleus():
    from fmphot.common import options

    args = options.parse_arguments([
        '--base-dir', '/tmp/x',
        '--ra', '13:09:48.082',
        '--dec', '-23:22:53.28',
        '--fit-host-prfs',
        '--nucleus-ra', '13:09:47.69',
        '--nucleus-dec', '-23:23:02.49',
        '--max-host-prfs', '8',
        '--spline-node-arcsec', '1.7',
    ])
    assert args.fit_host_prfs is True
    assert args.max_host_prfs == 8
    assert args.spline_node_arcsec == 1.7
    assert abs(args.nucleus_ra - 197.44870833) < 1e-5
    assert abs(args.nucleus_dec + 23.384025) < 1e-5


def test_galaxy_fit_uses_templates_only():
    from fmphot.analysis.photometry.fit import choose_galaxy_fit_indices

    settings = {
        'epochs': [1, 1, 0, 0, 0, 0, 2, 2],
        'n_coeff': 900,
        'n_epoch': 2,
        'n_img': 8,
        'patch': 127,
        'galaxy_fit_nmax': 0,
        'freeze_galaxy_on_templates': 1,
    }
    inds = choose_galaxy_fit_indices(settings)
    assert inds == [2, 3, 4, 5]
    assert all(settings['epochs'][i] == 0 for i in inds)
    assert 1 not in [settings['epochs'][i] for i in inds]


def test_extract_sn_cmat_accepts_sn_only_block():
    from fmphot.analysis.photometry.fit import extract_sn_cmat

    cmat = np.array([[4.0, 0.1], [0.1, 1.0]])
    out = extract_sn_cmat(cmat, {'n_epoch': 2, 'n_coeff': 10, 'n_img': 4,
                                 'fitSNoffset': 0})
    assert np.allclose(out, cmat)
    with pytest.raises(ValueError, match='None'):
        extract_sn_cmat(None, {'n_epoch': 2})


def test_sn_ampl_to_ujy_irac_pixel():
    from fmphot.analysis.photometry.fit import (
        MJY_SR_PER_ARCSEC2_TO_UJY, sn_ampl_to_ujy)

    flux = sn_ampl_to_ujy(1.0, 1.0, 1.2)
    assert abs(flux - MJY_SR_PER_ARCSEC2_TO_UJY * 1.44) < 1e-6


def test_initial_process_has_no_os_system():
    from fmphot.analysis.preprocess import mosaic as initial_process
    from fmphot.common import io as fmio

    src = open(initial_process.__file__).read()
    assert 'os.system' not in src
    assert 'fmio.promote_mosaics' in src
    assert callable(fmio.run_mopex)
    assert callable(fmio.move_file)


def test_promote_mosaics_uses_python_move(tmp_path):
    from fmphot.common.io import promote_mosaics, move_file

    combine = tmp_path / 'wd' / 'Combine'
    combine.mkdir(parents=True)
    for name in ('mosaic.fits', 'mosaic_cov.fits', 'mosaic_unc.fits'):
        (combine / name).write_bytes(b'fits')
    dest = tmp_path / 'out'
    dest.mkdir()
    promote_mosaics(str(tmp_path / 'wd'),
                    str(dest / 'sci.fits'),
                    str(dest / 'cov.fits'),
                    str(dest / 'unc.fits'))
    assert (dest / 'sci.fits').is_file()
    assert not combine.exists()
    other = tmp_path / 'moved.fits'
    move_file(str(dest / 'sci.fits'), str(other))
    assert other.is_file()


def test_numba_kernels_do_not_enable_openmp_parallel():
    """parallel=True starts OpenMP; later Pool fork() kills the workers."""
    from fmphot.analysis.photometry import interpolate as fast_model
    src = open(fast_model.__file__).read()
    assert '@njit(parallel=True' not in src
    assert 'prange' in src  # loops stay; they must not enable OpenMP


def test_fit_pool_is_started_before_numba_warmup():
    from fmphot.analysis.photometry import fit as phot
    from fmphot.analysis.photometry.interpolate import map_quadratic

    workers = phot.start_worker_pool(2)
    try:
        map_quadratic(np.ones((7, 7)), np.array([2.0, 3.1]),
                      np.array([2.0, 1.4]))
        assert workers.map(abs, [1, -2, 3]) == [1, 2, 3]
    finally:
        workers.close()
        workers.join()
        phot.pool = None


def test_use_model_pool_when_pool_name_missing():
    """Jacobian workers forked before `pool = ...` hit NameError on `pool`."""
    from fmphot.analysis.photometry import fit as phot

    old = getattr(phot, 'pool', 'MISSING')
    if hasattr(phot, 'pool'):
        del phot.pool
    try:
        assert phot._use_model_pool([0, 1, 2]) is False
        assert phot._use_model_pool([0]) is False
    finally:
        if old == 'MISSING':
            phot.pool = None
        else:
            phot.pool = old


def test_use_model_pool_in_parent_when_pool_exists():
    from fmphot.analysis.photometry import fit as phot

    old = phot.pool
    phot.pool = object()
    try:
        assert phot._use_model_pool([0, 1]) is True
        assert phot._use_model_pool([0]) is False
    finally:
        phot.pool = old


def test_worker_modelfn_guard_does_not_nameerror():
    """AT2017gfo: pool.map(pull_FN_lm) -> modelfn -> `pool is None`."""
    import multiprocessing
    from fmphot.analysis.photometry import fit as phot

    if hasattr(phot, 'pool'):
        del phot.pool
    workers = multiprocessing.Pool(processes=2)
    try:
        assert workers.map(phot._use_model_pool, [[0, 1], [0, 1, 2]]) == [
            False, False]
    finally:
        workers.close()
        workers.join()
        phot.pool = None


def test_start_worker_pool_binds_global_before_ping():
    from fmphot.analysis.photometry import fit as phot

    workers = phot.start_worker_pool(2)
    try:
        assert phot.pool is workers
        assert workers.map(phot._use_model_pool, [[0, 1], [0, 1]]) == [
            False, False]
    finally:
        workers.close()
        workers.join()
        phot.pool = None


def test_numpy_zeros_rejects_float64_shape():
    """NumPy 2: zeros([float64, float64]) is the AT2017gfo read_image crash."""
    i1 = np.float64(64.0)
    i2 = np.float64(191.0)
    with pytest.raises(TypeError, match='integer'):
        np.zeros([256 + (i2 - i1) * 2, 256 + (i2 - i1) * 2])


def test_robust_index_accepts_float64_bounds():
    """Production crash: pixelrange from WCS is float64; patch is 127."""
    from fmphot.analysis.photometry.fit import robust_index

    dat = np.arange(256 * 256, dtype=np.float64).reshape(256, 256)
    i1 = np.float64(64.0)
    i2 = np.float64(191.0)
    stamp = robust_index(dat, i1, i2, i1, i2)
    assert stamp.shape == (127, 127)
    assert stamp.dtype == dat.dtype
    assert stamp[0, 0] == dat[64, 64]
    assert stamp[-1, -1] == dat[190, 190]


def test_robust_index_pads_off_chip_float_bounds():
    from fmphot.analysis.photometry.fit import robust_index

    dat = np.arange(32 * 32, dtype=np.float32).reshape(32, 32)
    stamp = robust_index(dat, np.float64(-5.0), np.float64(122.0),
                         np.float64(-5.0), np.float64(122.0), fill_value=0)
    assert stamp.shape == (127, 127)
    assert stamp[0, 0] == 0
    assert stamp[5, 5] == dat[0, 0]


def test_read_image_127_patch_uses_integer_pixelrange(tmp_path):
    """read_image is the caller that died on 1864 IRAC frames."""
    from fmphot.analysis.photometry.fit import read_image

    n = 256
    ra0, dec0 = 197.45035416666664, -23.381484166666667
    data = np.ones((n, n), dtype=np.float32)
    data[100, 80] = 9.0
    path = str(tmp_path / 'cbcd.fits')
    hdu = fits.PrimaryHDU(data)
    hdu.header['BMJD_OBS'] = 58025.98
    hdu.header['CTYPE1'] = 'RA---TAN'
    hdu.header['CTYPE2'] = 'DEC--TAN'
    hdu.header['CRVAL1'] = ra0
    hdu.header['CRVAL2'] = dec0
    hdu.header['CRPIX1'] = 128.0
    hdu.header['CRPIX2'] = 128.0
    hdu.header['CDELT1'] = -0.000333333
    hdu.header['CDELT2'] = 0.000333333
    hdu.writeto(path)

    settings = {
        'patch': 127,
        'splineradius': 37,
        'splinepixelscale': 4.967111e-04,
    }
    sci, pix_xy, wcs_obj, pam, bad, mjd, pixelrange = read_image(
        path, pam=None, bad_pix_list=None, exts=[0, 0, 0],
        settings=settings, RA0=ra0, Dec0=dec0)
    assert all(isinstance(v, int) and not isinstance(v, bool)
               for v in pixelrange)
    assert sci[0].shape == (127, 127)
    assert pixelrange[1] - pixelrange[0] == 127
    assert pixelrange[3] - pixelrange[2] == 127


def test_stack_refuses_stale_residual_cube(tmp_path):
    from fmphot.analysis.subtractions.stack import stack_all_epochs

    fits.writeto(str(tmp_path / 'residuals.fits'),
                 np.zeros((2, 35, 35), dtype=np.float32))
    with open(str(tmp_path / 'paramfile.txt'), 'w') as handle:
        handle.write('patch 127\nimages ["a.fits", "b.fits"]\n')
        handle.write('epochs [1, 1]\nRA0 1.0\nDec0 -1.0\n')
    with pytest.raises(ValueError, match='stale residuals'):
        stack_all_epochs(str(tmp_path), ra=1.0, dec=-1.0, objname='x',
                         channel='ch2')


def _linear_residfn(P, wrap=None):
    if wrap is None:
        P, wrap = P
    idx = wrap[0]
    p0 = float(P[0])
    p1 = float(P[1])
    full = np.array([p0 + p1 - 1.0, 2.0 * p0 - 1.0, p1 - 0.5], dtype=np.float64)
    return full[np.array(idx, dtype=int)]


def test_accumulate_normal_eqns_matches_full_dense_jtj():
    from fmphot.analysis.photometry.optimizer import accumulate_normal_eqns

    params = np.array([0.2, 0.3], dtype=np.float64)
    scale = np.array([1.0, 1.0], dtype=np.float64)
    JtJ, Jtr = accumulate_normal_eqns(
        _linear_residfn, params, scale, [[0, 1], [2]], pool=None)
    J = np.array([[1.0, 1.0], [2.0, 0.0], [0.0, 1.0]], dtype=np.float64)
    resid = _linear_residfn(params, [list(range(3))])
    assert np.allclose(JtJ, J.T.dot(J))
    assert np.allclose(Jtr, J.T.dot(resid))


def test_miniLM_accumulated_solves_linear_least_squares():
    from fmphot.analysis.photometry.optimizer import miniLM_accumulated

    start = np.array([0.0, 0.0], dtype=np.float64)
    scale = np.array([1.0, 1.0], dtype=np.float64)
    P, F, Cmat = miniLM_accumulated(
        start, scale, _linear_residfn, [[0, 1], [2]],
        full_passdata=list(range(3)), maxiter=5, pool=None)
    # r = [p0+p1-1, 2p0-1, p1-0.5]; J^T J p = J^T d
    J = np.array([[1.0, 1.0], [2.0, 0.0], [0.0, 1.0]], dtype=np.float64)
    d = np.array([1.0, 1.0, 0.5], dtype=np.float64)
    expected = np.linalg.solve(J.T.dot(J), J.T.dot(d))
    assert np.allclose(P, expected, atol=1e-6)
    assert F < 1e-10
    assert Cmat is None


def test_galaxy_lm_uses_accumulated_normal_equations():
    from fmphot.analysis.photometry import fit
    src = open(fit.__file__).read()
    assert 'linear_galaxy_step' in src
    assert 'linear_sn_step' in src
    assert 'galaxy_fit_batches' in src
    assert 'accumulate_normal_eqns' in src
    assert 'stamp_median_skies' in src
    assert 'Re-solving galaxy after dithers locked' in src
    assert 'Reusing galaxy spline and dithers from iteration 0' in src
    assert 'parsed["SN_ampl"] = zeros' in src


def test_irac_sn_centroid_prior_is_subpixel():
    from fmphot.common.config import INSTRUMENT_DEFAULTS

    assert INSTRUMENT_DEFAULTS['irac']['SN_centroid_prior_arcsec'] <= 0.3
    assert INSTRUMENT_DEFAULTS['irac']['fitSNoffset'] == 0
    assert INSTRUMENT_DEFAULTS['irac']['freeze_galaxy_on_templates'] == 1


def test_spline_scan_refits_galaxy_after_centroid():
    from fmphot.analysis.photometry import spline_scan

    src = open(spline_scan.__file__).read()
    assert src.index('_centroid_frames') < src.index(
        'fit.linear_galaxy_step', src.index('_centroid_frames'))


def test_miniLM_accumulated_reuses_cached_jtj():
    from fmphot.analysis.photometry.optimizer import miniLM_accumulated

    calls = {'n': 0}

    def counting_residfn(P, wrap=None):
        calls['n'] += 1
        return _linear_residfn(P, wrap)

    start = np.array([0.0, 0.0], dtype=np.float64)
    scale = np.array([1.0, 1.0], dtype=np.float64)
    cache = {}
    miniLM_accumulated(
        start, scale, counting_residfn, [[0, 1], [2]],
        full_passdata=list(range(3)), maxiter=3, pool=None,
        reuse_jacobian=True, jacobian_cache=cache, cache_key='dithers')
    first = calls['n']
    assert cache.get('JtJ') is not None
    miniLM_accumulated(
        start, scale, counting_residfn, [[0, 1], [2]],
        full_passdata=list(range(3)), maxiter=3, pool=None,
        reuse_jacobian=True, jacobian_cache=cache, cache_key='dithers')
    second = calls['n'] - first
    assert second < first


def test_coord_cache_lru_evicts_oldest():
    from collections import OrderedDict
    from fmphot.analysis.photometry.fit import (
        COORD_CACHE_MAX, _cache_get, _cache_put)

    store = OrderedDict()
    for i in range(COORD_CACHE_MAX + 10):
        _cache_put(store, i, i)
    assert len(store) == COORD_CACHE_MAX
    assert _cache_get(store, 0) is None
    assert _cache_get(store, 10) == 10
    assert _cache_get(store, COORD_CACHE_MAX + 9) == COORD_CACHE_MAX + 9


def test_rfft_convolve_matches_complex_fft():
    from numpy.fft import fft2, ifft2, rfft2
    from fmphot.analysis.photometry.fit import rfft_convolve

    rng = np.random.default_rng(0)
    image = rng.normal(size=(32, 32))
    kernel = rng.normal(size=(32, 32))
    ref = np.real(ifft2(fft2(image) * fft2(kernel)))
    got = rfft_convolve(image, rfft2(kernel))
    assert np.allclose(got, ref, atol=1e-10)


def test_use_frame_jacobian_heuristic():
    from fmphot.analysis.photometry.optimizer import (
        _residual_prior_length, _use_frame_jacobian)

    assert _use_frame_jacobian(2, 932, 932 * 127 ** 2 + 2 * 1864)
    assert not _use_frame_jacobian(793, 117, 117 * 127 ** 2 + 2 * 1864)
    assert not _use_frame_jacobian(2, 2, 2)
    n_prior = _residual_prior_length(932, 127 ** 2 + 2 * 1864,
                                     932 * 127 ** 2 + 2 * 1864)
    assert n_prior == 2 * 1864


def test_frame_jacobian_stacks_pixels_and_zeros_priors():
    from fmphot.analysis.photometry.optimizer import Jacobian

    n_frames = 16
    n_pix = 8
    n_img = 3
    n_prior = 2 * n_img

    def residfn(P, wrap=None):
        if wrap is None:
            P, wrap = P
        payload = wrap[0]
        idx = payload[0] if isinstance(payload, tuple) else payload
        pix = []
        for i in idx:
            pix.extend([float(P[0]) + i, float(P[1]) - i]
                       + [0.0] * (n_pix - 2))
        priors = [0.1 * k for k in range(n_prior)]
        return np.array(pix + priors, dtype=np.float64)

    params = np.array([0.5, -0.25], dtype=np.float64)
    scale = np.array([1.0, 1.0], dtype=np.float64)
    frames = list(range(n_frames))
    datalen = n_frames * n_pix + n_prior
    J = Jacobian(residfn, scale * 1.e-6, [frames], params, scale,
                 params, datalen, True, pool=None)
    assert J.shape == (datalen, 2)
    assert np.allclose(J[:n_frames * n_pix:n_pix, 0], 1.0, atol=1e-6)
    assert np.allclose(J[1:n_frames * n_pix:n_pix, 1], 1.0, atol=1e-6)
    assert np.allclose(J[n_frames * n_pix:], 0.0, atol=1e-8)


def test_miniLM_accumulated_reuse_solves_linear_least_squares():
    from fmphot.analysis.photometry.optimizer import miniLM_accumulated

    start = np.array([0.0, 0.0], dtype=np.float64)
    scale = np.array([1.0, 1.0], dtype=np.float64)
    P, F, Cmat = miniLM_accumulated(
        start, scale, _linear_residfn, [[0, 1], [2]],
        full_passdata=list(range(3)), maxiter=5, pool=None,
        reuse_jacobian=True)
    J = np.array([[1.0, 1.0], [2.0, 0.0], [0.0, 1.0]], dtype=np.float64)
    d = np.array([1.0, 1.0, 0.5], dtype=np.float64)
    expected = np.linalg.solve(J.T.dot(J), J.T.dot(d))
    assert np.allclose(P, expected, atol=1e-6)
    assert F < 1e-10
    assert Cmat is None
