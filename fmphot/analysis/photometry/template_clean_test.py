"""In-sample proof that a 12-template host model leaves Gaussian residuals.

Fits a 1.7″ spline plus PRFs at NGC 4993 and other significant
sources (never AT2017gfo) on a small template set. Science frames
are not used. Success is not a flat image: the galaxy core is
noisier because of Poisson counts. Success is that the residual
is no longer PRF-shaped.

Diagnostics (all in-sample unless ``n_holdout > 0``):

* leftover nuclear PRF amplitude after the host model
* weighted residual–PRF correlation in the 8–15″ annulus
* fraction of ``|pull| > 3`` versus the Gaussian expectation 0.0027
* median residual stamp

Do not propagate this model to science frames until the leftover
nuclear amplitude and PRF correlation are consistent with zero.
"""
import os
import time

import numpy as np

from fmphot.analysis.photometry.full_sub_test import (
    DEFAULT_NUCLEUS, DEFAULT_SN, coord_degrees, detect_residual_sources,
    fit_extra_amplitudes, prune_weak_sources, refine_nucleus_on_median,
    sky_sep_arcsec)
from fmphot.analysis.photometry.spline_scan import (
    _bind_fit_globals, _centroid_frames, _clear_spline_caches,
    _fit_galaxy_linear, _score_indices, _start_scan_pool, _stop_pool,
    apply_node_scale, median_residual_stamp, stamp_radius_arcsec,
    subset_template_frames)
from fmphot.common.config import find_run_config, settings_from_file
from fmphot.common.options import IRAC_PIXSCALE_ARCSEC

GAUSSIAN_ABS3 = 0.002699796
NUCLEUS_ANNULUS = (8.0, 15.0)
DEFAULT_N_TEMPLATES = 12
DEFAULT_NODE = 1.7


def leftover_prf_amplitude(resid, invvar, psf):
    """Linear leftover amplitude of one PRF in a residual stamp.

    Parameters
    ----------
    resid, invvar, psf : ndarray
        Matching 2-D maps. Pixels with ``invvar <= 0`` are ignored.

    Returns
    -------
    amp : float
        Best-fit leftover amplitude in the same units as ``resid``.
    sigma : float
        Formal uncertainty ``1 / sqrt(sum(invvar * psf^2))``.
    """
    resid = np.asarray(resid, dtype=np.float64)
    weight = np.asarray(invvar, dtype=np.float64)
    psf = np.asarray(psf, dtype=np.float64)
    good = weight > 0
    if not np.any(good):
        return np.nan, np.nan
    denom = float(np.sum(weight[good] * np.square(psf[good])))
    if denom <= 0:
        return np.nan, np.nan
    amp = float(np.sum(weight[good] * resid[good] * psf[good]) / denom)
    return amp, float(np.sqrt(1.0 / denom))


def prf_weighted_correlation(resid, invvar, psf, mask=None):
    """Weighted correlation of a residual with a PRF template.

    Parameters
    ----------
    resid, invvar, psf : ndarray
        Matching 2-D maps.
    mask : ndarray or None, optional
        If set, only ``True`` pixels are used.

    Returns
    -------
    corr : float
        Value in ``[-1, 1]``. ``0`` means no PRF-shaped leftover.
    """
    resid = np.asarray(resid, dtype=np.float64).ravel()
    weight = np.asarray(invvar, dtype=np.float64).ravel()
    psf = np.asarray(psf, dtype=np.float64).ravel()
    good = weight > 0
    if mask is not None:
        good = good & np.asarray(mask, dtype=bool).ravel()
    if not np.any(good):
        return np.nan
    w = weight[good]
    r = resid[good]
    p = psf[good]
    wr = np.sum(w * r * p)
    rr = np.sum(w * np.square(r))
    pp = np.sum(w * np.square(p))
    if rr <= 0 or pp <= 0:
        return np.nan
    return float(wr / np.sqrt(rr * pp))


def pull_tail_fraction(resid, invvar, mask=None, thresh=3.0):
    """Fraction of weighted pulls with absolute value above ``thresh``.

    Parameters
    ----------
    resid, invvar : ndarray
        Matching residual and inverse-variance maps.
    mask : ndarray or None, optional
        If set, only ``True`` pixels are used.
    thresh : float, optional
        Pull threshold. Default is 3.

    Returns
    -------
    fraction : float
        ``N(|pull| > thresh) / N``.
    n_pix : int
        Number of pixels in the sample.
    """
    resid = np.asarray(resid, dtype=np.float64)
    weight = np.asarray(invvar, dtype=np.float64)
    good = weight > 0
    if mask is not None:
        good = good & np.asarray(mask, dtype=bool)
    n_pix = int(np.sum(good))
    if n_pix == 0:
        return np.nan, 0
    pulls = resid[good] * np.sqrt(weight[good])
    return float(np.mean(np.abs(pulls) > float(thresh))), n_pix


def nucleus_annulus_mask(n, pixscale=IRAC_PIXSCALE_ARCSEC,
                         inner=NUCLEUS_ANNULUS[0], outer=NUCLEUS_ANNULUS[1]):
    """Boolean mask for the NGC 4993 annulus on a stamp centered on the SN.

    Parameters
    ----------
    n : int
        Stamp side length.
    pixscale : float, optional
        Arcsec per native pixel.
    inner, outer : float, optional
        Annulus edges in arcseconds.

    Returns
    -------
    mask : ndarray
        ``(n, n)`` boolean array.
    """
    radius = stamp_radius_arcsec(n, pixscale=pixscale)
    return (radius >= float(inner)) & (radius < float(outer))


def _mean_leftover_on_frames(fit, parsed, indices, ra, dec, skies, mask=None):
    """Average leftover nuclear PRF amplitude over frames.

    Parameters
    ----------
    fit : module
        Bound fitter.
    parsed : dict
        Current host parameters.
    indices : sequence of int
        Frames to score.
    ra, dec : float
        Nucleus coordinates in degrees.
    skies : dict
        Frozen sky pedestals.
    mask : ndarray or None, optional
        Optional pixel mask (e.g. 8–15″).

    Returns
    -------
    amp : float
        Inverse-variance weighted mean leftover amplitude.
    sigma : float
        Combined formal uncertainty.
    corr : float
        Mean PRF correlation on the same pixels.
    """
    amps = []
    vars_ = []
    corrs = []
    for i in indices:
        model = fit.indiv_model((i, parsed, 0, skies))
        resid = (np.asarray(fit.all_data['scidata'][i], dtype=np.float64)
                 - model)
        inv = np.asarray(fit.all_data['invvars'][i], dtype=np.float64)
        pam = fit.all_data['pixel_area_map'][i]
        psf = fit.make_pixelized_PSF_at(parsed, i, ra, dec) / pam
        if mask is not None:
            use = mask & (inv > 0)
            amp, sig = leftover_prf_amplitude(
                np.where(use, resid, 0.0), np.where(use, inv, 0.0), psf)
            corr = prf_weighted_correlation(resid, inv, psf, mask=mask)
        else:
            amp, sig = leftover_prf_amplitude(resid, inv, psf)
            corr = prf_weighted_correlation(resid, inv, psf)
        if np.isfinite(amp) and np.isfinite(sig) and sig > 0:
            amps.append(amp)
            vars_.append(sig ** 2)
        if np.isfinite(corr):
            corrs.append(corr)
    if not amps:
        return np.nan, np.nan, np.nan
    w = 1.0 / np.asarray(vars_, dtype=np.float64)
    amp = float(np.sum(w * np.asarray(amps)) / np.sum(w))
    sigma = float(np.sqrt(1.0 / np.sum(w)))
    corr = float(np.mean(corrs)) if corrs else np.nan
    return amp, sigma, corr


def run_template_clean_test(base_dir, out_dir, n_templates=DEFAULT_N_TEMPLATES,
                            node_arcsec=DEFAULT_NODE, n_cpu=8, max_sources=8,
                            sn_ra=None, sn_dec=None, nucleus_ra=None,
                            nucleus_dec=None, pixscale=IRAC_PIXSCALE_ARCSEC):
    """Fit a 12-template host model and score in-sample PRF leftovers.

    Parameters
    ----------
    base_dir : str
        Existing photometry run (``fmphot.yaml`` and CBCDs).
    out_dir : str
        Output directory. Must not be the production run root.
    n_templates : int, optional
        Template frames to load. Default is 12.
    node_arcsec : float, optional
        Spline node spacing. Default is 1.7.
    n_cpu : int, optional
        Worker processes. Default is 8.
    max_sources : int, optional
        Host PRF catalog cap, including NGC 4993.
    sn_ra, sn_dec : float or None, optional
        Transient degrees. ``None`` uses TNS AT2017gfo.
    nucleus_ra, nucleus_dec : float or None, optional
        NGC 4993 degrees. ``None`` uses the catalog nucleus.
    pixscale : float, optional
        Native pixel scale in arcsec/pixel.

    Returns
    -------
    result : dict
        Diagnostics and output paths.
    """
    from fmphot.analysis.photometry import fit
    from fmphot.analysis.photometry.optimizer import save_img
    from scipy.stats import scoreatpercentile

    if sn_ra is None or sn_dec is None:
        sn_ra, sn_dec = coord_degrees(*DEFAULT_SN)
    else:
        sn_ra, sn_dec = float(sn_ra), float(sn_dec)
    if nucleus_ra is None or nucleus_dec is None:
        nucleus_ra, nucleus_dec = coord_degrees(*DEFAULT_NUCLEUS)
    else:
        nucleus_ra, nucleus_dec = float(nucleus_ra), float(nucleus_dec)

    os.makedirs(out_dir, exist_ok=True)
    settings = settings_from_file(find_run_config(base_dir))
    settings, chosen = subset_template_frames(settings, n_templates)
    settings['base_dir'] = os.path.abspath(out_dir)
    settings['n_cpu'] = int(n_cpu)
    settings['n_iter'] = 1
    settings['iterative_centroid'] = 0
    settings['freeze_galaxy_on_templates'] = 1
    settings['fitSNoffset'] = 0
    settings['extra_sources'] = []
    settings['extra_ampl'] = np.zeros(0, dtype=np.float64)
    settings = fit.finish_settings(settings)
    apply_node_scale(settings, float(node_arcsec))
    train_inds = list(range(settings['n_img']))
    print('Template-clean test: {0} templates from {1}'.format(
        settings['n_img'], chosen))
    print('  in-sample {0}  patch={1}  node={2}"'.format(
        train_inds, settings['patch'], node_arcsec))

    _bind_fit_globals(fit, settings)
    print('Loading PSFs and {0} frames'.format(settings['n_img']))
    all_data = fit.get_PSFs(settings)
    all_data = fit.get_data(settings, all_data)
    settings['flux_scale'] = float(scoreatpercentile(all_data['scidata'], 99))
    _bind_fit_globals(fit, settings, all_data=all_data)
    fit.map_quadratic(np.ones((7, 7)), np.array([2.0, 3.1]),
                      np.array([2.0, 1.4]))

    pool = None
    try:
        pool = _start_scan_pool(fit, settings, all_data, settings['n_cpu'])
        _clear_spline_caches(fit)
        t0 = time.time()
        parsed, _chi2, chi2_before = _fit_galaxy_linear(
            fit, settings, train_inds)
        parsed = _centroid_frames(fit, parsed, train_inds)
        skies = fit.stamp_median_skies(
            all_data['scidata'], all_data['invvars'], train_inds)
        P, chi2_gal, _ = fit.linear_galaxy_step(
            fit.unparseP(parsed, settings), list(train_inds), skies=skies)
        parsed = fit.parseP(P, settings)

        spline_stats, spline_resid, spline_inv = _score_indices(
            fit, parsed, all_data, train_inds, 'spline_', pixscale)
        median = median_residual_stamp(spline_resid, spline_inv)
        save_img(median.astype(np.float32),
                 os.path.join(out_dir, 'template_residual_spline.fits'))

        nuc_ra, nuc_dec = refine_nucleus_on_median(
            median, nucleus_ra, nucleus_dec, fit, train_inds[0])
        print('Nucleus refined {0:.2f}" from catalog'.format(
            sky_sep_arcsec(nuc_ra, nuc_dec, nucleus_ra, nucleus_dec)))
        sources = detect_residual_sources(
            median, sn_ra, sn_dec, nuc_ra, nuc_dec, fit,
            train_inds[0], max_sources=max_sources)
        fit.settings['extra_sources'] = sources
        amps = np.zeros(len(sources), dtype=np.float64)
        chi2_joint = chi2_gal
        for it in range(3):
            amps = fit_extra_amplitudes(fit, parsed, train_inds, skies)
            if it == 0:
                sources, amps = prune_weak_sources(sources, amps)
                fit.settings['extra_sources'] = sources
                fit.settings['extra_ampl'] = amps
                print('Kept {0} host PRFs'.format(len(sources)))
            P, chi2_joint, _ = fit.linear_galaxy_step(
                fit.unparseP(parsed, settings), list(train_inds), skies=skies)
            parsed = fit.parseP(P, settings)
        amps = fit_extra_amplitudes(fit, parsed, train_inds, skies)
        for src, amp in zip(sources, amps):
            src['amp'] = float(amp)
            print('  {0} amp={1:.4g}'.format(src['name'], amp))

        host_stats, host_resid, host_inv = _score_indices(
            fit, parsed, all_data, train_inds, 'host_', pixscale)
        host_med = median_residual_stamp(host_resid, host_inv)
        stamp_path = os.path.join(out_dir, 'template_residual_clean.fits')
        save_img(host_med.astype(np.float32), stamp_path)

        annulus = nucleus_annulus_mask(host_med.shape[0], pixscale=pixscale)
        leftover_amp, leftover_sig, leftover_corr = _mean_leftover_on_frames(
            fit, parsed, train_inds, sources[0]['ra'], sources[0]['dec'],
            skies, mask=annulus)
        tail, n_tail = pull_tail_fraction(host_resid, host_inv, mask=annulus)
        tail_all, n_all = pull_tail_fraction(host_resid, host_inv)
        nsig = (abs(leftover_amp) / leftover_sig
                if leftover_sig and np.isfinite(leftover_sig) else np.nan)
        passed = (
            np.isfinite(nsig) and nsig < 3.0
            and np.isfinite(leftover_corr) and abs(leftover_corr) < 0.15)

        report = os.path.join(out_dir, 'template_clean_test.txt')
        lines = [
            'method in_sample_template_clean',
            'n_templates {0}'.format(settings['n_img']),
            'node_arcsec {0}'.format(node_arcsec),
            'n_sources {0}'.format(len(sources)),
            'chi2_before {0:.6g}'.format(chi2_before),
            'chi2_spline {0:.6g}'.format(chi2_gal),
            'chi2_host {0:.6g}'.format(chi2_joint),
            'leftover_nucleus_amp {0:.6g}'.format(leftover_amp),
            'leftover_nucleus_sigma {0:.6g}'.format(leftover_sig),
            'leftover_nucleus_nsig {0:.3f}'.format(nsig),
            'prf_corr_8-15 {0:.4f}'.format(leftover_corr),
            'pull_gt3_8-15 {0:.4g}  n={1}  gaussian={2:.4g}'.format(
                tail, n_tail, GAUSSIAN_ABS3),
            'pull_gt3_all {0:.4g}  n={1}'.format(tail_all, n_all),
            'host_rms_8-15 {0:.4g}'.format(
                host_stats.get('host_rms_8-15', np.nan)),
            'spline_rms_8-15 {0:.4g}'.format(
                spline_stats.get('spline_rms_8-15', np.nan)),
            'seconds {0:.1f}'.format(time.time() - t0),
            'clean_enough {0}'.format(passed),
            'stamp {0}'.format(stamp_path),
        ]
        with open(report, 'w') as handle:
            handle.write('\n'.join(lines) + '\n')
        print('\n'.join(lines))
        if passed:
            print('In-sample host model is consistent with no leftover '
                  'PRF at NGC 4993. Inspect {0}.'.format(stamp_path))
        else:
            print('In-sample residuals are still PRF-shaped. Do not '
                  'propagate this model to science frames. Inspect {0}.'
                  .format(stamp_path))
        return {
            'sources': sources,
            'amps': amps,
            'leftover_amp': leftover_amp,
            'leftover_sigma': leftover_sig,
            'prf_corr': leftover_corr,
            'passed': passed,
            'stamp': stamp_path,
            'report': report,
        }
    finally:
        _stop_pool(pool)
        fit.pool = None
        fit.settings['extra_sources'] = []
        fit.settings['extra_ampl'] = np.zeros(0, dtype=np.float64)
