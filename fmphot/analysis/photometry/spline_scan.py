"""Hold-out proxy for IRAC subtraction quality vs spline node spacing.

Fits the galaxy spline with a linear least-squares solve on a
training subset, centroids every loaded frame, then re-solves the
galaxy with those dithers locked. The node is chosen from hold-out
χ²/pixel inside 8″ of the stamp center (the SN on the host
envelope). The nucleus of NGC 4993 is ~10.7″ off-axis and is
reported separately; it must not pick the node.

A node is recommended only if training χ² drops by at least 2×.
Otherwise the table is printed and the scan aborts.

Writes only under ``out_dir``. Production ``residuals.fits`` is
not touched.
"""
import os
import time
from collections import OrderedDict

import numpy as np

from fmphot.common.config import find_run_config, settings_from_file
from fmphot.common.options import IRAC_PIXSCALE_ARCSEC, irac_spline_params

ANNULI_ARCSEC = (
    (0.0, 3.0),
    (3.0, 8.0),
    (8.0, 15.0),
    (15.0, 30.0),
    (30.0, 75.0),
)
SN_APERTURE_ARCSEC = 8.0
DEFAULT_NODES = (4.0, 2.0, 1.7, 1.2)
DEFAULT_N_TEMPLATES = 48
DEFAULT_N_HOLDOUT = 12
SCORE_KEY = 'holdout_chi2_per_pix_r8'
MAX_CHI2_RATIO = 0.5
IMAGE_LIST_KEYS = ('images', 'epochs', 'psfs', 'errscale')


def annulus_key(inner, outer, prefix=''):
    """Column name for one residual annulus.

    Parameters
    ----------
    inner : float
        Inner radius in arcseconds.
    outer : float
        Outer radius in arcseconds.
    prefix : str, optional
        Prepended to the key (e.g. ``'holdout_'``).

    Returns
    -------
    key : str
        ``'{prefix}rms_{inner}-{outer}'``.
    """
    def _fmt(val):
        return str(int(val)) if float(val) == int(val) else '{0:g}'.format(val)

    return '{0}rms_{1}-{2}'.format(prefix, _fmt(inner), _fmt(outer))


def stamp_radius_arcsec(n, pixscale=IRAC_PIXSCALE_ARCSEC):
    """On-sky radius of every pixel in an ``n x n`` stamp.

    Parameters
    ----------
    n : int
        Stamp side length.
    pixscale : float, optional
        Native pixel scale in arcsec/pixel.

    Returns
    -------
    radius : ndarray
        ``(n, n)`` radii in arcseconds from the stamp center.
    """
    n = int(n)
    center = 0.5 * (n - 1)
    yy, xx = np.ogrid[:n, :n]
    return np.sqrt((xx - center)**2 + (yy - center)**2) * float(pixscale)


def residual_annulus_rms(resid, invvar, pixscale=IRAC_PIXSCALE_ARCSEC,
                         annuli=ANNULI_ARCSEC, prefix=''):
    """RMS of unweighted residuals in radial annuli.

    Parameters
    ----------
    resid : ndarray
        ``(n_img, n, n)`` or ``(n, n)`` science minus model.
    invvar : ndarray
        Matching inverse-variance weights. Pixels with
        ``invvar <= 0`` are ignored.
    pixscale : float, optional
        Native pixel scale in arcsec/pixel.
    annuli : sequence of tuple, optional
        ``(inner, outer)`` edges in arcseconds.
    prefix : str, optional
        Prepended to every output key.

    Returns
    -------
    stats : dict
        ``chi2``, ``n_pix``, ``chi2_per_pix``, and one ``rms_*``
        key per annulus, all with ``prefix``.
    """
    resid = np.asarray(resid, dtype=np.float64)
    invvar = np.asarray(invvar, dtype=np.float64)
    if resid.ndim == 2:
        resid = resid[None, ...]
        invvar = invvar[None, ...]
    radius = stamp_radius_arcsec(resid.shape[-1], pixscale=pixscale)
    good = invvar > 0
    pulls2 = np.square(resid) * invvar
    chi2 = float(np.sum(pulls2[good]))
    n_pix = int(np.sum(good))
    stats = {
        prefix + 'chi2': chi2,
        prefix + 'n_pix': n_pix,
        prefix + 'chi2_per_pix': chi2 / n_pix if n_pix else np.nan,
    }
    for inner, outer in annuli:
        mask = good & (radius >= inner) & (radius < outer)
        key = annulus_key(inner, outer, prefix=prefix)
        if not np.any(mask):
            stats[key] = np.nan
        else:
            stats[key] = float(np.sqrt(np.mean(np.square(resid[mask]))))
    inner = good & (radius < float(SN_APERTURE_ARCSEC))
    n_inner = int(np.sum(inner))
    stats[prefix + 'n_pix_r8'] = n_inner
    if n_inner:
        stats[prefix + 'chi2_per_pix_r8'] = float(np.sum(pulls2[inner])) / n_inner
        stats[prefix + 'rms_r8'] = float(np.sqrt(np.mean(np.square(resid[inner]))))
    else:
        stats[prefix + 'chi2_per_pix_r8'] = np.nan
        stats[prefix + 'rms_r8'] = np.nan
    return stats


def median_residual_stamp(resid, invvar):
    """Pixel-wise median residual; a cheap stand-in for a drizzle stack.

    Parameters
    ----------
    resid : ndarray
        ``(n_img, n, n)`` residuals.
    invvar : ndarray
        Matching inverse-variance weights.

    Returns
    -------
    median : ndarray
        ``(n, n)`` median. Masked pixels are NaN.
    """
    resid = np.asarray(resid, dtype=np.float64)
    invvar = np.asarray(invvar, dtype=np.float64)
    if resid.ndim == 2:
        resid = resid[None, ...]
        invvar = invvar[None, ...]
    masked = np.where(invvar > 0, resid, np.nan)
    with np.errstate(all='ignore'):
        return np.nanmedian(masked, axis=0)


def recommend_node(rows, score_key=SCORE_KEY, rel_tol=0.10,
                   max_chi2_ratio=0.5):
    """Coarsest node within ``rel_tol`` of the best hold-out score.

    Smaller ``score_key`` is better. Rows whose training χ² did not
    drop below ``max_chi2_ratio`` of the pre-fit value are ignored
    so a stalled LM cannot recommend a node.

    Parameters
    ----------
    rows : sequence of dict
        Scan rows with ``node_arcsec`` and ``score_key``. Coarser
        nodes should come first.
    score_key : str, optional
        Key to minimize. Default is hold-out χ²/pixel.
    rel_tol : float, optional
        Accept a node if its score is no more than this fraction
        worse than the best score. Default is 0.10.
    max_chi2_ratio : float, optional
        Maximum ``chi2_ratio`` (after/before) counted as a
        successful fit. Default is 0.5.

    Returns
    -------
    node_arcsec : float or None
        Recommended spacing, or ``None`` if no node converged.
    """
    usable = []
    for row in rows:
        if not np.isfinite(row.get(score_key, np.nan)):
            continue
        ratio = row.get('chi2_ratio')
        if ratio is not None and float(ratio) > float(max_chi2_ratio):
            continue
        usable.append(row)
    if not usable:
        return None
    best = min(float(row[score_key]) for row in usable)
    if best <= 0:
        return float(usable[0]['node_arcsec'])
    for row in usable:
        if (float(row[score_key]) - best) / best <= float(rel_tol):
            return float(row['node_arcsec'])
    return float(usable[-1]['node_arcsec'])


def split_train_holdout(n, n_holdout):
    """Stride-spaced hold-out indices from ``n`` loaded frames.

    Parameters
    ----------
    n : int
        Number of loaded frames.
    n_holdout : int
        Number of hold-out frames. Must be ``>= 1`` and ``< n``.

    Returns
    -------
    train : list of int
        Training indices.
    holdout : list of int
        Hold-out indices, spaced through the dither sequence.

    Raises
    ------
    ValueError
        If the split would leave no training or no hold-out frames.
    """
    from fmphot.analysis.photometry.fit import _pick_strided

    n = int(n)
    n_holdout = int(n_holdout)
    if n_holdout < 1 or n_holdout >= n:
        raise ValueError(
            'need 1 <= n_holdout < n_templates (got n_holdout={0}, n={1})'
            .format(n_holdout, n))
    holdout = _pick_strided(list(range(n)), n_holdout)
    train = [i for i in range(n) if i not in set(holdout)]
    return train, holdout


def subset_template_frames(settings, n_templates):
    """Stride-sample template (epoch 0) frames from a run config.

    Parameters
    ----------
    settings : dict
        Flat settings with ``images`` and integer ``epochs``.
    n_templates : int
        Maximum number of templates to keep.

    Returns
    -------
    subset : dict
        Shallow copy with per-image lists truncated.
    chosen : list of int
        Indices into the original lists.

    Raises
    ------
    ValueError
        If there are no epoch-0 frames.
    """
    from fmphot.analysis.photometry.fit import _pick_strided

    epochs = [int(ep) for ep in settings['epochs']]
    templ = [i for i, ep in enumerate(epochs) if ep == 0]
    if not templ:
        raise ValueError('No template (epoch 0) frames in the run config')
    chosen = _pick_strided(templ, int(n_templates))
    subset = dict(settings)
    for key in IMAGE_LIST_KEYS:
        if key in subset and isinstance(subset[key], list):
            subset[key] = [subset[key][i] for i in chosen]
    return subset, chosen


def apply_node_scale(settings, node_arcsec):
    """Set ``splineradius``, ``splinepixelscale``, and ``n_coeff``.

    Parameters
    ----------
    settings : dict
        Flat fitter settings; updated in place.
    node_arcsec : float
        Requested node spacing in arcseconds.

    Returns
    -------
    settings : dict
        The same dictionary.
    """
    from fmphot.analysis.photometry.fit import reshape_coeffs

    radius, s_deg = irac_spline_params(
        settings['patch'], node_arcsec=float(node_arcsec))
    settings['splineradius'] = int(radius)
    settings['splinepixelscale'] = float(s_deg)
    settings['n_coeff'] = int(reshape_coeffs(
        coeffs=np.zeros(100000), radius=radius, return_coeffs_not_size=0))
    return settings


def _init_scan_worker(settings, all_data):
    """Bind ``fit.py`` globals in a spawned worker.

    ``run_phot`` assigns the module-level ``all_data`` name before
    it forks. The scan must do the same in each spawn, or
    ``_coord_store`` raises ``NameError: all_data is not defined``.

    Parameters
    ----------
    settings : dict
        Fitter settings for this node scale.
    all_data : dict
        Loaded stamps and PRFs.

    Returns
    -------
    None
    """
    import fmphot.common.threads as threads
    from fmphot.analysis.photometry import fit

    threads.init_worker()
    fit.settings = settings
    fit.all_data = all_data
    fit.itr = 0
    fit._galaxy_j_cache = {}


def _stop_pool(pool):
    """Close and join a pool if it exists.

    Parameters
    ----------
    pool : multiprocessing.Pool or None
        Worker pool.

    Returns
    -------
    None
    """
    if pool is None:
        return
    pool.close()
    pool.join()


def _start_scan_pool(fit, settings, all_data, n_cpu):
    """Spawn workers that receive ``settings`` and ``all_data``.

    A fork pool started before ``fit.all_data`` exists (or before
    ``apply_node_scale``) leaves workers with a stale or missing
    global. Spawn + initializer avoids that.

    Parameters
    ----------
    fit : module
        ``fmphot.analysis.photometry.fit``.
    settings : dict
        Current fitter settings.
    all_data : dict
        Loaded stamps and PRFs.
    n_cpu : int
        Worker count.

    Returns
    -------
    pool : multiprocessing.pool.Pool
        Spawn-context pool; also stored as ``fit.pool``.
    """
    import multiprocessing

    n_cpu = max(int(n_cpu or 1), 1)
    ctx = multiprocessing.get_context('spawn')
    pool = ctx.Pool(
        processes=n_cpu, initializer=_init_scan_worker,
        initargs=(settings, all_data))
    _bind_fit_globals(fit, settings, all_data=all_data, pool=pool)
    return pool


def _bind_fit_globals(fit, settings, all_data=None, pool=None):
    """Point ``fit.py`` module globals at this scan's state.

    Parameters
    ----------
    fit : module
        ``fmphot.analysis.photometry.fit``.
    settings : dict
        Current fitter settings.
    all_data : dict or None, optional
        Shared data store.
    pool : multiprocessing.Pool or None, optional
        Worker pool.

    Returns
    -------
    None
    """
    fit.settings = settings
    if all_data is not None:
        fit.all_data = all_data
    if pool is not None:
        fit.pool = pool
    fit.itr = 0
    fit._galaxy_j_cache = {}


def _clear_spline_caches(fit):
    """Drop spline-coordinate and galaxy-Jacobian caches.

    Parameters
    ----------
    fit : module
        ``fmphot.analysis.photometry.fit``.

    Returns
    -------
    None
    """
    store = getattr(fit, 'all_data', None)
    if isinstance(store, dict):
        for name in ('_xy', '_radec'):
            cache = store.get(name)
            if isinstance(cache, OrderedDict):
                cache.clear()
    fit._galaxy_j_cache = {}


def stamp_median_skies(scidata, invvars, indices):
    """Per-frame sky from the median of weighted stamp pixels.

    Parameters
    ----------
    scidata : sequence of ndarray
        Science stamps.
    invvars : sequence of ndarray
        Inverse-variance stamps.
    indices : sequence of int
        Frames to measure.

    Returns
    -------
    skies : dict
        ``{image_index: sky}``.
    """
    from fmphot.analysis.photometry.fit import stamp_median_skies as _skies
    return _skies(scidata, invvars, indices)


def _fit_galaxy_linear(fit, settings, train_inds):
    """One linear least-squares galaxy solve on the training frames.

    Parameters
    ----------
    fit : module
        ``fmphot.analysis.photometry.fit`` with globals bound.
    settings : dict
        Current fitter settings.
    train_inds : sequence of int
        Images that may update the spline.

    Returns
    -------
    parsed : dict
        Best-fit named parameters.
    chi2 : float
        Training χ² after the linear step.
    chi2_before : float
        Training χ² before the linear step.
    """
    parsed = {
        'coeffs': fit.reshape_coeffs(
            np.zeros(settings['n_coeff']), radius=settings['splineradius']),
        'dRA': np.zeros(settings['n_img'], dtype=np.float64),
        'dDec': np.zeros(settings['n_img'], dtype=np.float64),
        'sndRA_offset': settings['sndRA_offset'],
        'sndDec_offset': settings['sndDec_offset'],
        'SN_ampl': np.zeros(settings['n_epoch'], dtype=np.float64),
    }
    parsed = fit.parseP(fit.unparseP(parsed, settings), settings)
    P, chi2, chi2_before = fit.linear_galaxy_step(
        fit.unparseP(parsed, settings), list(train_inds))
    return fit.parseP(P, settings), chi2, chi2_before


def _centroid_frames(fit, parsed, indices):
    """Fit per-frame dRA/dDec with the galaxy held fixed.

    Parameters
    ----------
    fit : module
        ``fmphot.analysis.photometry.fit`` with globals bound.
    parsed : dict
        Current parameters; dithers are updated in place.
    indices : sequence of int
        Frames to centroid (training and hold-out).

    Returns
    -------
    parsed : dict
        The same dictionary after the dither updates.
    """
    P = fit.unparseP(parsed, fit.settings)
    jobs = [(i, P) for i in indices]
    if fit.pool is not None and len(jobs) > 1:
        results = fit.pool.map(fit._centroid_one_image, jobs)
    else:
        results = [fit._centroid_one_image(job) for job in jobs]
    for i, dra, ddec in results:
        parsed['dRA'][i] = dra
        parsed['dDec'][i] = ddec
    return parsed


def _score_indices(fit, parsed, all_data, indices, prefix, pixscale):
    """Residual stats for a subset of loaded frames.

    Parameters
    ----------
    fit : module
        ``fmphot.analysis.photometry.fit``.
    parsed : dict
        Current parameters.
    all_data : dict
        Loaded stamps and inverse variances.
    indices : sequence of int
        Frames to score.
    prefix : str
        Key prefix (``'train_'`` or ``'holdout_'``).
    pixscale : float
        Native pixel scale in arcsec/pixel.

    Returns
    -------
    stats : dict
        Annulus and χ² statistics.
    resid : ndarray
        ``(n_sel, n, n)`` residuals.
    invvar : ndarray
        Matching inverse variances.
    """
    indices = list(indices)
    models = fit.modelfn(parsed, im_ind=indices)
    sci = np.array([all_data['scidata'][i] for i in indices], dtype=np.float64)
    inv = np.array([all_data['invvars'][i] for i in indices], dtype=np.float64)
    resid = sci - models
    stats = residual_annulus_rms(resid, inv, pixscale=pixscale, prefix=prefix)
    return stats, resid, inv


def format_scan_table(rows, recommended=None):
    """Pretty-print hold-out (and train) scores as a fixed-width table.

    Parameters
    ----------
    rows : sequence of dict
        Output of :func:`run_spline_scan`.
    recommended : float or None, optional
        Node spacing to mark with ``*``.

    Returns
    -------
    text : str
        Multi-line table.
    """
    rms_keys = [annulus_key(a, b, prefix='holdout_') for a, b in ANNULI_ARCSEC]
    header = (
        '{0:>8} {1:>8} {2:>7} {3:>11} {4:>11} {5:>6} {6:>6} {7:>7} '.format(
            'node"', 'actual"', 'n_coef', 'hold r<8"', 'train r<8"',
            'gap', 'χ²rat', 'time_s')
        + ' '.join('{0:>10}'.format(k.replace('holdout_rms_', ''))
                   for k in rms_keys)
        + '  pick'
    )
    lines = [header]
    for row in rows:
        mark = '*' if (recommended is not None
                       and np.isclose(row['node_arcsec'], recommended)) else ''
        train = float(row.get('train_chi2_per_pix_r8', np.nan))
        hold = float(row.get('holdout_chi2_per_pix_r8', np.nan))
        gap = (hold / train) if train else np.nan
        lines.append(
            '{0:8.2f} {1:8.2f} {2:7d} {3:11.4g} {4:11.4g} {5:6.2f} '
            '{6:6.3f} {7:7.1f} '.format(
                row['node_arcsec'], row['actual_arcsec'], row['n_coeff'],
                hold, train, gap, float(row.get('chi2_ratio', np.nan)),
                row['seconds'])
            + ' '.join('{0:10.4g}'.format(row[k]) for k in rms_keys)
            + '  {0}'.format(mark)
        )
    return '\n'.join(lines)


def run_spline_scan(base_dir, out_dir, n_templates=DEFAULT_N_TEMPLATES,
                    n_holdout=DEFAULT_N_HOLDOUT, nodes=DEFAULT_NODES,
                    n_cpu=8, pixscale=IRAC_PIXSCALE_ARCSEC):
    """Fit training templates; pick the node from hold-out residuals.

    Parameters
    ----------
    base_dir : str
        Existing photometry run (read for ``fmphot.yaml`` and CBCDs).
    out_dir : str
        Directory for the report and median hold-out stamps. Must
        not be the production run root if a fit is writing there.
    n_templates : int, optional
        Stride-sampled template frames to load. Default is 16.
    n_holdout : int, optional
        Held-out frames used only for scoring. Default is 4.
    nodes : sequence of float, optional
        Requested node spacings in arcseconds, coarse to fine.
    n_cpu : int, optional
        Worker processes. Default is 8.
    pixscale : float, optional
        Native pixel scale in arcsec/pixel.

    Returns
    -------
    rows : list of dict
        One result dict per node scale.
    recommended : float or None
        Knee from :func:`recommend_node` on hold-out χ²/pixel.
    """
    from fmphot.analysis.photometry import fit
    from fmphot.analysis.photometry.optimizer import save_img
    from scipy.stats import scoreatpercentile

    os.makedirs(out_dir, exist_ok=True)
    settings = settings_from_file(find_run_config(base_dir))
    settings, chosen = subset_template_frames(settings, n_templates)
    settings['base_dir'] = os.path.abspath(out_dir)
    settings['n_cpu'] = int(n_cpu)
    settings['n_iter'] = 1
    settings['iterative_centroid'] = 0
    settings['freeze_galaxy_on_templates'] = 1
    settings = fit.finish_settings(settings)
    train_inds, holdout_inds = split_train_holdout(
        settings['n_img'], n_holdout)
    print('Spline scan: {0} templates from {1}'.format(
        settings['n_img'], chosen))
    print('  train {0}  holdout {1}  patch={2}'.format(
        train_inds, holdout_inds, settings['patch']))

    _bind_fit_globals(fit, settings)
    print('Loading PSFs and {0} frames'.format(settings['n_img']))
    all_data = fit.get_PSFs(settings)
    all_data = fit.get_data(settings, all_data)
    settings['flux_scale'] = float(scoreatpercentile(all_data['scidata'], 99))
    # Bind before any worker starts. run_phot does this with ``global``.
    _bind_fit_globals(fit, settings, all_data=all_data)
    fit.map_quadratic(np.ones((7, 7)), np.array([2.0, 3.1]),
                      np.array([2.0, 1.4]))

    rows = []
    pool = None
    try:
        for node in [float(v) for v in nodes]:
            apply_node_scale(settings, node)
            _stop_pool(pool)
            pool = _start_scan_pool(
                fit, settings, all_data, settings['n_cpu'])
            _clear_spline_caches(fit)
            actual = float(settings['splinepixelscale']) * 3600.0
            print('--- node {0:.2f}" (actual {1:.2f}", n_coeff={2}) ---'.format(
                node, actual, settings['n_coeff']))
            t0 = time.time()
            parsed, _chi2_d0, chi2_before = _fit_galaxy_linear(
                fit, settings, train_inds)
            parsed = _centroid_frames(
                fit, parsed, train_inds + holdout_inds)
            P, lm_chi2, _chi2_mid = fit.linear_galaxy_step(
                fit.unparseP(parsed, settings), list(train_inds))
            parsed = fit.parseP(P, settings)
            train_stats, _tr, _ti = _score_indices(
                fit, parsed, all_data, train_inds, 'train_', pixscale)
            hold_stats, hold_resid, hold_inv = _score_indices(
                fit, parsed, all_data, holdout_inds, 'holdout_', pixscale)
            median = median_residual_stamp(hold_resid, hold_inv)
            stamp_path = os.path.join(
                out_dir, 'holdout_median_node{0:.2f}.fits'.format(node))
            save_img(median.astype(np.float32), stamp_path)
            ratio = (lm_chi2 / chi2_before) if chi2_before else np.nan
            row = {
                'node_arcsec': node,
                'actual_arcsec': actual,
                'n_coeff': int(settings['n_coeff']),
                'splineradius': int(settings['splineradius']),
                'lm_chi2': lm_chi2,
                'chi2_before': chi2_before,
                'chi2_ratio': ratio,
                'seconds': time.time() - t0,
                'median_stamp': stamp_path,
            }
            row.update(train_stats)
            row.update(hold_stats)
            rows.append(row)
            train_c = row['train_chi2_per_pix_r8']
            hold_c = row['holdout_chi2_per_pix_r8']
            gap = (hold_c / train_c) if train_c else np.nan
            print('  hold r<8″ χ²/pix={0:.4g}  train r<8″ χ²/pix={1:.4g}  '
                  'gap={2:.2f}  χ² ratio={3:.3f}  {4:.1f}s'.format(
                      hold_c, train_c, gap, ratio, row['seconds']))
            if not np.isfinite(ratio) or ratio > MAX_CHI2_RATIO:
                print('ABORT: training χ² did not drop (ratio {0:.3f}). '
                      'The linear galaxy solve failed; do not use this '
                      'table to choose --spline-node-arcsec.'.format(ratio))
                break
    finally:
        _stop_pool(pool)
        fit.pool = None

    recommended = recommend_node(rows, max_chi2_ratio=MAX_CHI2_RATIO)
    table = format_scan_table(rows, recommended=recommended)
    report = os.path.join(out_dir, 'spline_scan.txt')
    with open(report, 'w') as handle:
        handle.write(table + '\n')
        handle.write('method linear_galaxy_after_centroid\n')
        handle.write('score_key {0}\n'.format(SCORE_KEY))
        handle.write('sn_aperture_arcsec {0}\n'.format(SN_APERTURE_ARCSEC))
        handle.write('max_chi2_ratio {0}\n'.format(MAX_CHI2_RATIO))
        handle.write('recommended_node_arcsec {0}\n'.format(recommended))
        handle.write('train_inds {0}\n'.format(train_inds))
        handle.write('holdout_inds {0}\n'.format(holdout_inds))
    print(table)
    if recommended is None:
        print('No node converged (training χ² did not drop). '
              'Do not use this table to choose --spline-node-arcsec. '
              'Wrote {0}'.format(report))
    else:
        print('Recommended --spline-node-arcsec {0} '
              '(coarsest converged node within 10% of the best '
              'hold-out χ²/pixel). Wrote {1}'.format(recommended, report))
    return rows, recommended
