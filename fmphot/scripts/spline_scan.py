#!/usr/bin/env python
"""``fmphot-spline-scan``: hold-out proxy for IRAC spline node scale."""
import argparse
import os

import fmphot.common.threads  # noqa: F401


def parse_args(argv=None):
    """Parse spline-scan command-line arguments.

    Parameters
    ----------
    argv : list of str or None, optional
        Tokens without the program name. ``None`` uses ``sys.argv``.

    Returns
    -------
    args : argparse.Namespace
        Parsed options.
    """
    parser = argparse.ArgumentParser(
        prog='fmphot-spline-scan',
        description=(
            'Fit the galaxy spline on a few training templates and '
            'score held-out templates. Hold-out χ²/pixel is the proxy '
            'for subtraction quality. Does not overwrite production '
            'residuals or models.'))
    parser.add_argument('--base-dir', required=True,
                        help='Existing photometry run (fmphot.yaml + CBCDs).')
    parser.add_argument('--out-dir', default=None,
                        help='Report directory. Default is BASE-DIR/spline_scan.')
    parser.add_argument('--n-templates', type=int, default=48,
                        help='Stride-sampled template frames to load (default 48).')
    parser.add_argument('--n-holdout', type=int, default=12,
                        help='Held-out frames used only for scoring (default 12).')
    parser.add_argument('--nodes', type=float, nargs='+',
                        default=[4.0, 2.0, 1.7, 1.2],
                        help='Node spacings in arcsec, coarse to fine.')
    parser.add_argument('--nprocesses', type=int, default=8,
                        help='Worker processes (default 8). Use ~48 here.')
    return parser.parse_args(argv)


def main(argv=None):
    """Entry point for ``fmphot-spline-scan``.

    Parameters
    ----------
    argv : list of str or None, optional
        CLI tokens. Default is ``sys.argv[1:]``.

    Returns
    -------
    None
    """
    args = parse_args(argv)
    out_dir = args.out_dir
    if out_dir is None:
        out_dir = os.path.join(args.base_dir, 'spline_scan')
    if os.path.abspath(out_dir) == os.path.abspath(args.base_dir):
        raise SystemExit(
            '--out-dir must not be the production --base-dir')
    from fmphot.analysis.photometry.spline_scan import run_spline_scan
    run_spline_scan(
        args.base_dir, out_dir, n_templates=args.n_templates,
        n_holdout=args.n_holdout, nodes=args.nodes,
        n_cpu=args.nprocesses)


if __name__ == '__main__':
    main()
