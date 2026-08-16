"""Current analysis package layout; legacy shims are gone."""
import argparse
import builtins
import importlib

import pytest

from fmphot.analysis import photometry, preprocess, subtractions
from fmphot.analysis.photometry import fit, interpolate, optimizer
from fmphot.analysis.preprocess import mosaic, sort
from fmphot.analysis.subtractions import insert, setup, stack


def test_subpackages_are_importable():
    assert photometry.fit is fit
    assert subtractions.setup is setup
    assert preprocess.sort is sort


def test_legacy_module_names_are_gone():
    gone = [
        'fmphot.analysis.DavidsNM',
        'fmphot.analysis.NM',
        'fmphot.analysis.new_phot',
        'fmphot.analysis.fast_model',
        'fmphot.analysis.forward_model',
        'fmphot.analysis.forward_model_cluster',
        'fmphot.analysis.new_phot_elliptical',
        'fmphot.analysis.param_data',
        'fmphot.analysis.find_coords',
        'fmphot.analysis.inject_fake_stars',
        'fmphot.analysis.initial_process',
        'fmphot.analysis.sort_files',
        'fmphot.analysis.insert_into_subtractions',
        'fmphot.analysis.stack_subtractions',
        'fmphot.analysis.subtraction_setup',
        'fmphot.analysis.redo_subtractions',
        'fmphot.analysis.photometry.cluster',
        'fmphot.analysis.photometry.elliptical',
        'fmphot.analysis.photometry.model',
        'fmphot.analysis.photometry.nm',
        'fmphot.analysis.preprocess.paths',
        'fmphot.common.download_spitzer',
    ]
    for name in gone:
        with pytest.raises(ModuleNotFoundError):
            importlib.import_module(name)


def test_analysis_package_does_not_reexport_legacy_aliases():
    import fmphot.analysis as analysis
    for name in ('DavidsNM', 'new_phot', 'fast_model', 'param_data',
                 'subtraction_setup', 'initial_process'):
        assert not hasattr(analysis, name)


def test_public_callables_come_from_new_modules():
    from fmphot.analysis.photometry.fit import run_phot, robust_index
    from fmphot.analysis.subtractions.setup import setup_subtractions_irac
    from fmphot.analysis.subtractions.stack import stack_all_epochs
    from fmphot.analysis.subtractions.insert import insert_into_subtractions
    from fmphot.analysis.preprocess.sort import sort_files_irac
    from fmphot.analysis.preprocess.mosaic import initial_process
    from fmphot.analysis.photometry.interpolate import map_quadratic
    assert run_phot is fit.run_phot
    assert robust_index is fit.robust_index
    assert setup_subtractions_irac is setup.setup_subtractions_irac
    assert stack_all_epochs is stack.stack_all_epochs
    assert insert_into_subtractions is insert.insert_into_subtractions
    assert sort_files_irac is sort.sort_files_irac
    assert initial_process is mosaic.initial_process
    assert map_quadratic is interpolate.map_quadratic


def test_pipeline_uses_new_package_names():
    from fmphot.scripts import pipeline
    src = open(pipeline.__file__).read()
    assert 'fmphot.analysis.subtractions' in src
    assert 'fmphot.analysis.photometry.fit' in src
    assert 'fmphot.analysis.preprocess' in src
    assert "param_data.analysis_dir" not in src
    assert 'run_phot(run_file)' in src


def test_star_import_modules_keep_builtin_max_min_via_new_paths():
    for mod in (fit, optimizer, insert, setup):
        assert mod.max is builtins.max, '%s.max is not builtin' % mod.__name__
        assert mod.min is builtins.min, '%s.min is not builtin' % mod.__name__


def test_redo_is_import_safe():
    from fmphot.analysis.subtractions import redo
    assert callable(redo.parseCmat)
    assert callable(redo.main)


def test_cluster_and_elliptical_flags_are_gone():
    from fmphot.common import options
    parser = argparse.ArgumentParser()
    options.add_common_arguments(parser)
    dests = {action.dest for action in parser._actions}
    assert 'cluster' not in dests
    assert 'elliptical' not in dests
