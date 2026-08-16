#!/usr/bin/env python
"""``fmphot-clean`` console entry: remove reduction products under ``--base-dir``."""
import fmphot.common.threads  # noqa: F401
import glob
import os
import shutil

from fmphot.common import options


def clean_dirs(basedir):
    """Delete pipeline products and epoch directories under ``basedir``.

    Parameters
    ----------
    basedir : str
        Reduction root.
    """
    for file_glob in ['*.pickle', '*.txt', '*.log', '*.sh', '*.fits', '*.yaml']:
        for file in glob.glob(os.path.join(basedir, file_glob)):
            if not os.path.isfile(file):
                continue
            print('Deleting file: {0}'.format(file))
            os.remove(file)

    for subdir_glob in ['sub_stack_*', 'psfs', '*:*', 'r*', 'ut*', 'rawdata']:
        for subdir in glob.glob(os.path.join(basedir, subdir_glob)):
            if not os.path.isdir(subdir):
                continue
            print('Deleting directory: {0}'.format(subdir))
            shutil.rmtree(subdir)


def main(argv=None):
    """Entry point for ``fmphot-clean``.

    Parameters
    ----------
    argv : list of str, optional
        CLI tokens. Default is ``sys.argv[1:]``.
    """
    args = options.parse_arguments(
        argv, require_coords=False,
        usage='fmphot-clean --base-dir DIR')
    basedir = args.base_dir
    if not os.path.exists(basedir):
        print('ERROR: basedir={0} does not exist'.format(basedir))
        raise SystemExit(1)
    clean_dirs(basedir)


if __name__ == '__main__':
    main()
