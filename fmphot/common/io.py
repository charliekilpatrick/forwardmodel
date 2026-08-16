"""Python-owned file and mopex process helpers.

These wrap ``shutil`` and ``subprocess`` so mosaic/insert code does not
call ``os.system``.
"""
from __future__ import annotations

import glob
import os
import shutil
import subprocess


MOPEX_WORK_DIRS = (
    'BoxOutlier', 'ReInterp', 'Overlap_Corr', 'Detect',
    'DualOutlier', 'Outlier', 'Interp', 'Medfilter', 'Coadd',
    'cal', 'cdf',
)
MOPEX_WORK_FILES = ('addkeyword.txt', 'FIF.tbl', 'header_list.tbl')


def copy_tree(src, dest):
    """Copy a directory tree, replacing ``dest`` if it already exists.

    Parameters
    ----------
    src : str
        Source directory.
    dest : str
        Destination directory.

    Returns
    -------
    str
        ``dest``.
    """
    if os.path.exists(dest):
        shutil.rmtree(dest)
    shutil.copytree(src, dest)
    return dest


def copy_file(src, dest):
    """Copy a file, creating parent directories as needed.

    Parameters
    ----------
    src, dest : str
        Source and destination paths.

    Returns
    -------
    str
        ``dest``.
    """
    os.makedirs(os.path.dirname(dest) or '.', exist_ok=True)
    shutil.copy2(src, dest)
    return dest


def move_file(src, dest):
    """Move a file, replacing ``dest`` if it exists.

    Parameters
    ----------
    src, dest : str
        Source and destination paths.

    Returns
    -------
    str
        ``dest``.

    Raises
    ------
    FileNotFoundError
        If ``src`` does not exist.
    """
    if not os.path.exists(src):
        raise FileNotFoundError(src)
    os.makedirs(os.path.dirname(dest) or '.', exist_ok=True)
    if os.path.exists(dest):
        os.remove(dest)
    shutil.move(src, dest)
    return dest


def remove_path(path):
    """Remove a file or directory tree if it exists.

    Parameters
    ----------
    path : str
        File or directory to delete.

    Returns
    -------
    bool
        ``True`` if something was removed, else ``False``.
    """
    if os.path.isdir(path):
        shutil.rmtree(path)
        return True
    if os.path.isfile(path):
        os.remove(path)
        return True
    return False


def copy_mopex_support(mopex_dir, workdir):
    """Copy mopex ``cal/``, ``cdf/``, and the csh environment into ``workdir``.

    Parameters
    ----------
    mopex_dir : str
        Installed mopex root.
    workdir : str
        Epoch working directory.
    """
    for name in ('cal', 'cdf'):
        copy_tree(os.path.join(mopex_dir, name), os.path.join(workdir, name))
    env = os.path.join(mopex_dir, 'mopex-script-env.csh')
    if os.path.isfile(env):
        copy_file(env, os.path.join(workdir, 'mopex-script-env.csh'))


def cleanup_mopex_work(workdir):
    """Delete intermediate mopex directories and namelist files.

    Parameters
    ----------
    workdir : str
        Epoch working directory.
    """
    for name in MOPEX_WORK_DIRS:
        remove_path(os.path.join(workdir, name))
    for name in MOPEX_WORK_FILES:
        remove_path(os.path.join(workdir, name))
    for path in glob.glob(os.path.join(workdir, '*.nl')):
        remove_path(path)


def promote_mosaics(workdir, dest_image, dest_cov, dest_unc):
    """Move mopex Combine mosaics to their final names and remove Combine.

    Parameters
    ----------
    workdir : str
        Epoch working directory containing ``Combine/``.
    dest_image, dest_cov, dest_unc : str
        Destination paths for science, coverage, and uncertainty mosaics.
    """
    combine = os.path.join(workdir, 'Combine')
    move_file(os.path.join(combine, 'mosaic.fits'), dest_image)
    move_file(os.path.join(combine, 'mosaic_cov.fits'), dest_cov)
    move_file(os.path.join(combine, 'mosaic_unc.fits'), dest_unc)
    remove_path(combine)


def run_mopex(workdir, channel, inp, use_fif=False):
    """Run ``overlap.pl`` and ``mosaic.pl`` with mopex's csh environment.

    Parameters
    ----------
    workdir : str
        Directory that already contains namelists and input lists.
    channel : str
        IRAC channel (``ch1``–``ch4``).
    inp : str
        Extra arguments passed to both Perl scripts (usually empty).
    use_fif : bool, optional
        If True, use the ``_nofid`` namelists.

    Returns
    -------
    int
        Process return code (always 0 on success).

    Raises
    ------
    RuntimeError
        If either Perl script fails.
    """
    ch = str(channel).replace('ch', 'I')
    suffix = '_nofid' if use_fif else ''
    script = os.path.join(workdir, 'run.sh')
    with open(script, 'w') as handle:
        handle.write('cd {0}\n'.format(workdir))
        handle.write('source mopex-script-env.csh\n')
        handle.write('overlap.pl -n overlap_{0}{1}.nl {2} > overlap.log\n'.format(
            ch, suffix, inp))
        handle.write('mosaic.pl -n mosaic_{0}{1}.nl {2} > mosaic.log\n'.format(
            ch, suffix, inp))
    result = subprocess.run(['/bin/csh', script], check=False)
    if result.returncode != 0:
        raise RuntimeError('mopex failed in {0} (status {1})'.format(
            workdir, result.returncode))
    return result.returncode
