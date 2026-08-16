#!/usr/bin/env python
"""``fmphot-template-clean``: 12-template in-sample host subtraction proof."""
import os

import fmphot.common.threads  # noqa: F401
from fmphot.common.options import ArgumentParser


def parse_args(argv=None):
    """Parse template-clean test arguments.

    Parameters
    ----------
    argv : list of str or None, optional
        Tokens without the program name. ``None`` uses ``sys.argv``.

    Returns
    -------
    args : argparse.Namespace
        Parsed options.
    """
    parser = ArgumentParser(
        prog='fmphot-template-clean',
        description=(
            'In-sample test on a few template frames: spline plus '
            'host PRFs (NGC 4993 and other sources, never AT2017gfo). '
            'Reports leftover nuclear PRF amplitude and pull tails. '
            'Does not touch science frames or production residuals.'))
    parser.add_argument('--base-dir', required=True,
                        help='Existing photometry run (fmphot.yaml + CBCDs).')
    parser.add_argument('--out-dir', default=None,
                        help='Report directory. Default is '
                        'BASE-DIR/template_clean_test.')
    parser.add_argument('--n-templates', type=int, default=12,
                        help='Template frames to load (default 12).')
    parser.add_argument('--node-arcsec', type=float, default=1.7,
                        help='Spline node spacing in arcsec (default 1.7).')
    parser.add_argument('--max-sources', type=int, default=8,
                        help='Host PRF catalog cap, including NGC 4993.')
    parser.add_argument('--nprocesses', type=int, default=8,
                        help='Worker processes (default 8).')
    parser.add_argument('--sn-ra', default='13:09:48.082',
                        help='Transient RA (default TNS AT2017gfo).')
    parser.add_argument('--sn-dec', default='-23:22:53.28',
                        help='Transient Dec (default TNS AT2017gfo).')
    parser.add_argument('--nucleus-ra', default='13:09:47.69',
                        help='NGC 4993 RA.')
    parser.add_argument('--nucleus-dec', default='-23:23:02.49',
                        help='NGC 4993 Dec.')
    return parser.parse_args(argv)


def main(argv=None):
    """Entry point for ``fmphot-template-clean``.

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
        out_dir = os.path.join(args.base_dir, 'template_clean_test')
    if os.path.abspath(out_dir) == os.path.abspath(args.base_dir):
        raise SystemExit('--out-dir must not be the production --base-dir')
    from fmphot.analysis.photometry.full_sub_test import coord_degrees
    from fmphot.analysis.photometry.template_clean_test import (
        run_template_clean_test)
    sn_ra, sn_dec = coord_degrees(args.sn_ra, args.sn_dec)
    nucleus_ra, nucleus_dec = coord_degrees(args.nucleus_ra, args.nucleus_dec)
    run_template_clean_test(
        args.base_dir, out_dir, n_templates=args.n_templates,
        node_arcsec=args.node_arcsec, n_cpu=args.nprocesses,
        max_sources=args.max_sources, sn_ra=sn_ra, sn_dec=sn_dec,
        nucleus_ra=nucleus_ra, nucleus_dec=nucleus_dec)


if __name__ == '__main__':
    main()
