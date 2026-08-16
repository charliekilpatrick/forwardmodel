"""Limited-frame test: subtract every host source except AT2017gfo.

Fits the galaxy spline on training templates, detects significant
leftover peaks (always including NGC 4993; never AT2017gfo), and
solves one shared PRF amplitude per source. That host model is
frozen and applied to hold-out templates and science frames. The
only free science parameter is the SN amplitude at the TNS
coordinates.

This is a diagnostic, not a production photometry path. A perfect
zero residual is not expected: IRAC PRF mismatch and saturated
cores remain. The test asks whether host point sources plus the
spline remove the template flux that is not AT2017gfo.
"""
import os
import time

import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.ndimage import maximum_filter

from fmphot.analysis.photometry.spline_scan import (
    _bind_fit_globals, _centroid_frames, _clear_spline_caches,
    _fit_galaxy_linear, _score_indices, _start_scan_pool, _stop_pool,
    apply_node_scale, median_residual_stamp, split_train_holdout)
from fmphot.common.config import find_run_config, settings_from_file
from fmphot.common.options import IRAC_PIXSCALE_ARCSEC, parse_coord

IMAGE_LIST_KEYS = ('images', 'epochs', 'psfs', 'errscale')
DEFAULT_NUCLEUS = ('13:09:47.69', '-23:23:02.49')
DEFAULT_SN = ('13:09:48.082', '-23:22:53.28')
EXCLUDE_SN_ARCSEC = 2.5
MERGE_ARCSEC = 1.7
DEFAULT_N_TEMPLATES = 16
DEFAULT_N_HOLDOUT = 4
DEFAULT_N_SCIENCE = 8
DEFAULT_MAX_SOURCES = 15


def coord_degrees(ra, dec):
    """Return RA/Dec in degrees from strings or a ``SkyCoord``.

    Parameters
    ----------
    ra, dec : str or float
        Sexagesimal, decimal degrees, or unused if ``ra`` is a
        ``SkyCoord`` (then ``dec`` is ignored).

    Returns
    -------
    ra, dec : float
        Degrees.
    """
    if isinstance(ra, SkyCoord):
        return float(ra.ra.deg), float(ra.dec.deg)
    coord = parse_coord(str(ra), str(dec))
    if coord is None:
        raise ValueError('cannot parse coordinates {0} {1}'.format(ra, dec))
    return float(coord.ra.deg), float(coord.dec.deg)


def sky_sep_arcsec(ra1, dec1, ra2, dec2):
    """Great-circle separation in arcseconds.

    Parameters
    ----------
    ra1, dec1, ra2, dec2 : float
        Coordinates in degrees.

    Returns
    -------
    sep : float
        Separation in arcseconds.
    """
    a = SkyCoord(float(ra1) * u.deg, float(dec1) * u.deg)
    b = SkyCoord(float(ra2) * u.deg, float(dec2) * u.deg)
    return float(a.separation(b).arcsec)


def stamp_peak_to_sky(i_st, j_st, fit, frame_i):
    """Convert a stamp pixel to RA/Dec using one loaded frame.

    Parameters
    ----------
    i_st, j_st : float
        Stamp row and column.
    fit : module
        ``fmphot.analysis.photometry.fit``.
    frame_i : int
        Image index whose WCS is used.

    Returns
    -------
    ra, dec : float
        Degrees.
    """
    return fit.stamp_ij_to_sky(
        i_st, j_st, fit.all_data['wcs'][frame_i],
        fit.all_data['pix_xy'][frame_i], fit.settings['patch'])


def detect_residual_sources(median, sn_ra, sn_dec, nucleus_ra, nucleus_dec,
                            fit, frame_i, max_sources=DEFAULT_MAX_SOURCES,
                            min_sep_arcsec=MERGE_ARCSEC,
                            exclude_sn_arcsec=EXCLUDE_SN_ARCSEC,
                            pixscale=IRAC_PIXSCALE_ARCSEC):
    """Peak-detect host sources on a median residual; keep the nucleus.

    AT2017gfo is never added. Peaks within ``min_sep_arcsec`` of an
    accepted source are dropped. NGC 4993 is inserted first.

    Parameters
    ----------
    median : ndarray
        ``(n, n)`` median residual.
    sn_ra, sn_dec : float
        Transient coordinates in degrees.
    nucleus_ra, nucleus_dec : float
        NGC 4993 coordinates in degrees.
    fit : module
        Bound fitter (WCS from ``frame_i``).
    frame_i : int
        Frame used to convert stamp pixels to sky.
    max_sources : int, optional
        Maximum catalog size, including the nucleus.
    min_sep_arcsec : float, optional
        Merge radius.
    exclude_sn_arcsec : float, optional
        Hole around AT2017gfo.
    pixscale : float, optional
        Arcsec per native pixel.

    Returns
    -------
    sources : list of dict
        Each has ``name``, ``ra``, ``dec``, ``peak``.
    """
    median = np.asarray(median, dtype=np.float64)
    finite = np.isfinite(median)
    work = np.where(finite, median, 0.0)
    sky = work[finite]
    rms = float(np.median(np.abs(sky - np.median(sky)))) * 1.4826
    threshold = max(5.0 * rms, 0.08)
    min_sep_pix = max(int(round(float(min_sep_arcsec) / float(pixscale))), 2)
    neigh = maximum_filter(work, size=2 * min_sep_pix + 1)
    peak_mask = finite & (work == neigh) & (work > threshold)
    ys, xs = np.where(peak_mask)
    order = np.argsort(work[ys, xs])[::-1]
    sources = [{
        'name': 'NGC4993',
        'ra': float(nucleus_ra),
        'dec': float(nucleus_dec),
        'peak': float('nan'),
    }]
    for y, x in zip(ys[order], xs[order]):
        ra, dec = stamp_peak_to_sky(float(y), float(x), fit, frame_i)
        if sky_sep_arcsec(ra, dec, sn_ra, sn_dec) < float(exclude_sn_arcsec):
            continue
        if any(sky_sep_arcsec(ra, dec, s['ra'], s['dec']) < float(min_sep_arcsec)
               for s in sources):
            continue
        sources.append({
            'name': 'src{0}'.format(len(sources)),
            'ra': ra,
            'dec': dec,
            'peak': float(work[y, x]),
        })
        if len(sources) >= int(max_sources):
            break
    return sources


def refine_nucleus_on_median(median, nucleus_ra, nucleus_dec, fit, frame_i,
                             search_arcsec=2.0, pixscale=IRAC_PIXSCALE_ARCSEC):
    """Move NGC 4993 to the brightest residual pixel near the catalog.

    Parameters
    ----------
    median : ndarray
        Stamp residual used for the peak search.
    nucleus_ra, nucleus_dec : float
        Catalog nucleus in degrees.
    fit : module
        Bound fitter.
    frame_i : int
        Frame whose WCS converts pixels to sky.
    search_arcsec : float, optional
        Half-width of the search box.
    pixscale : float, optional
        Arcsec per native pixel.

    Returns
    -------
    ra, dec : float
        Refined nucleus coordinates in degrees.
    """
    i0, j0 = fit.stamp_ij_from_sky(
        nucleus_ra, nucleus_dec, fit.all_data['wcs'][frame_i],
        fit.all_data['pix_xy'][frame_i], fit.settings['patch'])
    half = max(int(round(float(search_arcsec) / float(pixscale))), 1)
    n = int(median.shape[0])
    i1 = max(int(round(i0)) - half, 0)
    i2 = min(int(round(i0)) + half + 1, n)
    j1 = max(int(round(j0)) - half, 0)
    j2 = min(int(round(j0)) + half + 1, n)
    cut = np.asarray(median[i1:i2, j1:j2], dtype=np.float64)
    if cut.size == 0 or not np.isfinite(cut).any():
        return float(nucleus_ra), float(nucleus_dec)
    work = np.where(np.isfinite(cut), cut, -np.inf)
    iy, ix = np.unravel_index(int(np.argmax(work)), work.shape)
    return stamp_peak_to_sky(i1 + iy, j1 + ix, fit, frame_i)


def prune_weak_sources(sources, amps, min_amp_frac=0.05):
    """Drop non-nucleus sources with tiny or negative PRF amplitudes.

    Parameters
    ----------
    sources : sequence of dict
        Current catalog; index 0 is NGC 4993.
    amps : array-like
        Fitted amplitudes.
    min_amp_frac : float, optional
        Keep a field source if ``amp > min_amp_frac * max(nucleus, 0)``.

    Returns
    -------
    sources : list of dict
        Pruned catalog.
    amps : ndarray
        Matching amplitudes.
    """
    amps = np.asarray(amps, dtype=np.float64)
    if len(sources) == 0:
        return list(sources), amps
    floor = max(float(amps[0]), 0.0) * float(min_amp_frac)
    keep = [0]
    for i in range(1, len(sources)):
        if float(amps[i]) > floor:
            keep.append(i)
    return [sources[i] for i in keep], amps[keep]


def subset_mixed_frames(settings, n_templates, n_science):
    """Stride-sample templates and science frames from a run config.

    Parameters
    ----------
    settings : dict
        Flat settings with ``images`` and integer ``epochs``.
    n_templates, n_science : int
        Maximum frames of each class.

    Returns
    -------
    subset : dict
        Shallow copy with per-image lists truncated.
    chosen : list of int
        Indices into the original lists.
    """
    from fmphot.analysis.photometry.fit import _pick_strided

    epochs = [int(ep) for ep in settings['epochs']]
    templ = [i for i, ep in enumerate(epochs) if ep == 0]
    sci = [i for i, ep in enumerate(epochs) if ep > 0]
    if not templ:
        raise ValueError('No template (epoch 0) frames in the run config')
    if not sci:
        raise ValueError('No science frames in the run config')
    chosen = _pick_strided(templ, int(n_templates)) + _pick_strided(
        sci, int(n_science))
    subset = dict(settings)
    for key in IMAGE_LIST_KEYS:
        if key in subset and isinstance(subset[key], list):
            subset[key] = [subset[key][i] for i in chosen]
    return subset, chosen


def fit_extra_amplitudes(fit, parsed, indices, skies):
    """Linear least-squares PRF amplitudes for ``settings['extra_sources']``.

    The spline and sky are frozen. Amplitudes are shared across
    ``indices`` (one number per source).

    Parameters
    ----------
    fit : module
        Bound fitter.
    parsed : dict
        Current parameters.
    indices : sequence of int
        Training frames.
    skies : dict
        Frozen sky pedestals.

    Returns
    -------
    amps : ndarray
        Source amplitudes, also stored on ``fit.settings``.
    """
    sources = list(fit.settings.get('extra_sources') or [])
    n_s = len(sources)
    if n_s == 0:
        fit.settings['extra_ampl'] = np.zeros(0, dtype=np.float64)
        return fit.settings['extra_ampl']
    fit.settings['extra_ampl'] = np.zeros(n_s, dtype=np.float64)
    jtj = np.zeros((n_s, n_s), dtype=np.float64)
    jtr = np.zeros(n_s, dtype=np.float64)
    for i in indices:
        model = fit.indiv_model((i, parsed, 0, skies))
        resid = np.ravel(np.asarray(fit.all_data['scidata'][i], dtype=np.float64)
                         - model)
        weight = np.ravel(np.asarray(fit.all_data['invvars'][i], dtype=np.float64))
        pam = fit.all_data['pixel_area_map'][i]
        cols = []
        for src in sources:
            psf = fit.make_pixelized_PSF_at(parsed, i, src['ra'], src['dec'])
            cols.append(np.ravel(psf / pam))
        design = np.column_stack(cols)
        jtj += design.T.dot(weight[:, None] * design)
        jtr += design.T.dot(weight * resid)
    jtj.flat[::n_s + 1] += 1.0e-6 * float(np.mean(np.diag(jtj)))
    amps = np.linalg.solve(jtj, jtr)
    fit.settings['extra_ampl'] = np.asarray(amps, dtype=np.float64)
    return fit.settings['extra_ampl']


def _write_catalog(path, sources, amps, sn_ra, sn_dec):
    """Write the fitted host-source catalog.

    Parameters
    ----------
    path : str
        Output text path.
    sources : sequence of dict
        Detected sources.
    amps : array-like
        Fitted amplitudes.
    sn_ra, sn_dec : float
        Transient coordinates in degrees.

    Returns
    -------
    None
    """
    with open(path, 'w') as handle:
        handle.write('# name ra dec amp_MJy_sr sep_from_SN_arcsec peak\n')
        for src, amp in zip(sources, amps):
            handle.write('{0} {1:.8f} {2:.8f} {3:.6g} {4:.3f} {5:.4g}\n'.format(
                src['name'], src['ra'], src['dec'], float(amp),
                sky_sep_arcsec(src['ra'], src['dec'], sn_ra, sn_dec),
                src.get('peak', float('nan'))))


def run_full_sub_test(base_dir, out_dir, n_templates=DEFAULT_N_TEMPLATES,
                      n_holdout=DEFAULT_N_HOLDOUT, n_science=DEFAULT_N_SCIENCE,
                      node_arcsec=2.0, n_cpu=8, max_sources=DEFAULT_MAX_SOURCES,
                      sn_ra=None, sn_dec=None, nucleus_ra=None,
                      nucleus_dec=None, pixscale=IRAC_PIXSCALE_ARCSEC):
    """Fit host sources on templates; leave only AT2017gfo on science.

    Parameters
    ----------
    base_dir : str
        Existing photometry run (``fmphot.yaml`` and CBCDs).
    out_dir : str
        Directory for stamps and the catalog. Must not be the
        production run root.
    n_templates, n_holdout, n_science : int, optional
        Frame counts. Hold-out is taken from the loaded templates.
    node_arcsec : float, optional
        Spline node spacing. Default is 2.0.
    n_cpu : int, optional
        Worker processes. Default is 8.
    max_sources : int, optional
        Host PRF catalog cap, including NGC 4993.
    sn_ra, sn_dec : float or None, optional
        Transient degrees. ``None`` uses the TNS AT2017gfo position.
    nucleus_ra, nucleus_dec : float or None, optional
        NGC 4993 degrees. ``None`` uses the catalog nucleus.
    pixscale : float, optional
        Native pixel scale in arcsec/pixel.

    Returns
    -------
    result : dict
        Source catalog, amplitudes, and residual statistics.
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
    settings, chosen = subset_mixed_frames(settings, n_templates, n_science)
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

    epochs = [int(ep) for ep in settings['epochs']]
    templ = [i for i, ep in enumerate(epochs) if ep == 0]
    sci_inds = [i for i, ep in enumerate(epochs) if ep > 0]
    train_rel, hold_rel = split_train_holdout(len(templ), n_holdout)
    train_inds = [templ[i] for i in train_rel]
    holdout_inds = [templ[i] for i in hold_rel]
    print('Full-sub test: {0} loaded from {1}'.format(
        settings['n_img'], chosen))
    print('  train {0}  holdout {1}  science {2}  patch={3}'.format(
        train_inds, holdout_inds, sci_inds, settings['patch']))
    print('  SN {0:.8f} {1:.8f}  nucleus {2:.8f} {3:.8f}'.format(
        sn_ra, sn_dec, nucleus_ra, nucleus_dec))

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
        parsed = _centroid_frames(fit, parsed, list(range(settings['n_img'])))
        skies = fit.stamp_median_skies(
            all_data['scidata'], all_data['invvars'], train_inds)
        P, chi2_gal, _ = fit.linear_galaxy_step(
            fit.unparseP(parsed, settings), list(train_inds), skies=skies)
        parsed = fit.parseP(P, settings)

        train_stats, train_resid, train_inv = _score_indices(
            fit, parsed, all_data, train_inds, 'spline_', pixscale)
        median = median_residual_stamp(train_resid, train_inv)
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
        print('Host PRF catalog ({0} sources):'.format(len(sources)))
        for src in sources:
            print('  {0}  {1:.6f} {2:.6f}  {3:.2f}" from SN'.format(
                src['name'], src['ra'], src['dec'],
                sky_sep_arcsec(src['ra'], src['dec'], sn_ra, sn_dec)))

        amps = np.zeros(len(sources), dtype=np.float64)
        chi2_joint = chi2_gal
        for it in range(3):
            amps = fit_extra_amplitudes(fit, parsed, train_inds, skies)
            if it == 0:
                sources, amps = prune_weak_sources(sources, amps)
                fit.settings['extra_sources'] = sources
                fit.settings['extra_ampl'] = amps
                print('Kept {0} host PRFs after pruning'.format(len(sources)))
            P, chi2_joint, _ = fit.linear_galaxy_step(
                fit.unparseP(parsed, settings), list(train_inds), skies=skies)
            parsed = fit.parseP(P, settings)
        amps = fit_extra_amplitudes(fit, parsed, train_inds, skies)
        for src, amp in zip(sources, amps):
            src['amp'] = float(amp)
            print('  {0} amp={1:.4g}'.format(src['name'], amp))

        host_train, host_resid, host_inv = _score_indices(
            fit, parsed, all_data, train_inds, 'host_train_', pixscale)
        host_hold, hold_resid, hold_inv = _score_indices(
            fit, parsed, all_data, holdout_inds, 'host_hold_', pixscale)
        save_img(median_residual_stamp(host_resid, host_inv).astype(np.float32),
                 os.path.join(out_dir, 'template_residual_host.fits'))
        hold_med = median_residual_stamp(hold_resid, hold_inv)
        save_img(hold_med.astype(np.float32),
                 os.path.join(out_dir, 'holdout_residual_host.fits'))
        save_img(hold_med.astype(np.float32),
                 os.path.join(out_dir, 'holdout_median_host.fits'))

        sci_host, sci_resid, sci_inv = _score_indices(
            fit, parsed, all_data, sci_inds, 'sci_host_', pixscale)
        save_img(median_residual_stamp(sci_resid, sci_inv).astype(np.float32),
                 os.path.join(out_dir, 'science_residual_host_only.fits'))

        P, chi2_sn, chi2_sn0, cmat = fit.linear_sn_step(P, sci_inds)
        parsed = fit.parseP(P, settings)
        sci_full, sci_full_resid, sci_full_inv = _score_indices(
            fit, parsed, all_data, sci_inds, 'sci_full_', pixscale)
        save_img(
            median_residual_stamp(sci_full_resid, sci_full_inv).astype(np.float32),
            os.path.join(out_dir, 'science_residual_host_and_sn.fits'))

        catalog = os.path.join(out_dir, 'host_sources.txt')
        _write_catalog(catalog, sources, amps, sn_ra, sn_dec)
        report = os.path.join(out_dir, 'full_sub_test.txt')
        lines = [
            'method spline_plus_host_prfs',
            'node_arcsec {0}'.format(node_arcsec),
            'n_sources {0}'.format(len(sources)),
            'chi2_gal_before {0:.6g}'.format(chi2_before),
            'chi2_gal_after {0:.6g}'.format(chi2_gal),
            'chi2_joint {0:.6g}'.format(chi2_joint),
            'chi2_sn_before {0:.6g}'.format(chi2_sn0),
            'chi2_sn_after {0:.6g}'.format(chi2_sn),
            'SN_ampl {0}'.format(list(parsed['SN_ampl'])),
            'seconds {0:.1f}'.format(time.time() - t0),
            'spline_train_r8 {0:.4g}'.format(
                train_stats.get('spline_chi2_per_pix_r8', np.nan)),
            'host_train_r8 {0:.4g}'.format(
                host_train.get('host_train_chi2_per_pix_r8', np.nan)),
            'spline_train_rms_8-15 {0:.4g}'.format(
                train_stats.get('spline_rms_8-15', np.nan)),
            'host_train_rms_8-15 {0:.4g}'.format(
                host_train.get('host_train_rms_8-15', np.nan)),
            'host_hold_r8 {0:.4g}'.format(
                host_hold.get('host_hold_chi2_per_pix_r8', np.nan)),
            'host_hold_rms_8-15 {0:.4g}'.format(
                host_hold.get('host_hold_rms_8-15', np.nan)),
            'sci_host_r8 {0:.4g}'.format(
                sci_host.get('sci_host_chi2_per_pix_r8', np.nan)),
            'sci_full_r8 {0:.4g}'.format(
                sci_full.get('sci_full_chi2_per_pix_r8', np.nan)),
            'nucleus_amp {0:.6g}'.format(float(amps[0]) if len(amps) else np.nan),
        ]
        with open(report, 'w') as handle:
            handle.write('\n'.join(lines) + '\n')
        print('\n'.join(lines))
        print('Wrote {0} and {1}'.format(report, catalog))
        print('science_residual_host_only.fits should show AT2017gfo; '
              'template_residual_host.fits should not.')
        return {
            'sources': sources,
            'amps': amps,
            'parsed': parsed,
            'cmat': cmat,
            'host_train': host_train,
            'host_hold': host_hold,
            'sci_host': sci_host,
            'sci_full': sci_full,
            'report': report,
        }
    finally:
        _stop_pool(pool)
        fit.pool = None
        fit.settings['extra_sources'] = []
        fit.settings['extra_ampl'] = np.zeros(0, dtype=np.float64)
