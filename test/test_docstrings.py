"""Public and private callables should have NumPy-style docstrings."""
import inspect
import importlib

import pytest

MODULES = [
    'fmphot',
    'fmphot.data',
    'fmphot.common',
    'fmphot.common.options',
    'fmphot.common.config',
    'fmphot.common.io',
    'fmphot.common.download',
    'fmphot.common.frames',
    'fmphot.common.threads',
    'fmphot.scripts',
    'fmphot.scripts.pipeline',
    'fmphot.scripts.clean',
    'fmphot.scripts.spline_scan',
    'fmphot.scripts.full_sub_test',
    'fmphot.scripts.template_clean_test',
    'fmphot.analysis',
    'fmphot.analysis.photometry',
    'fmphot.analysis.photometry.fit',
    'fmphot.analysis.photometry.interpolate',
    'fmphot.analysis.photometry.optimizer',
    'fmphot.analysis.photometry.spline_scan',
    'fmphot.analysis.photometry.full_sub_test',
    'fmphot.analysis.photometry.template_clean_test',
    'fmphot.analysis.subtractions',
    'fmphot.analysis.subtractions.setup',
    'fmphot.analysis.subtractions.insert',
    'fmphot.analysis.subtractions.stack',
    'fmphot.analysis.subtractions.redo',
    'fmphot.analysis.preprocess',
    'fmphot.analysis.preprocess.sort',
    'fmphot.analysis.preprocess.mosaic',
    'fmphot.analysis.preprocess.inject',
    'fmphot.analysis.preprocess.coords',
]


def _own_functions(module):
    for name, obj in inspect.getmembers(module, inspect.isfunction):
        if getattr(obj, '__module__', None) != module.__name__:
            continue
        yield name, obj


def _own_classes(module):
    for name, obj in inspect.getmembers(module, inspect.isclass):
        if getattr(obj, '__module__', None) != module.__name__:
            continue
        yield name, obj


def _has_documented_params(func):
    params = [
        p for p in inspect.signature(func).parameters.values()
        if p.name not in ('self', 'cls')
        and p.kind not in (inspect.Parameter.VAR_POSITIONAL,
                           inspect.Parameter.VAR_KEYWORD)
    ]
    return params


@pytest.mark.parametrize('modname', MODULES)
def test_module_has_docstring(modname):
    module = importlib.import_module(modname)
    assert inspect.getdoc(module), '{0} is missing a module docstring'.format(
        modname)


@pytest.mark.parametrize('modname', MODULES)
def test_functions_have_numpy_docstrings(modname):
    module = importlib.import_module(modname)
    missing = []
    for name, func in _own_functions(module):
        doc = inspect.getdoc(func) or ''
        qual = '{0}.{1}'.format(modname, name)
        if not doc.strip():
            missing.append('{0}: empty docstring'.format(qual))
            continue
        if _has_documented_params(func) and 'Parameters' not in doc:
            missing.append('{0}: missing Parameters section'.format(qual))
    assert not missing, 'NumPy docstring issues:\n  ' + '\n  '.join(missing)


@pytest.mark.parametrize('modname', MODULES)
def test_classes_and_methods_have_docstrings(modname):
    module = importlib.import_module(modname)
    missing = []
    for cname, cls in _own_classes(module):
        if not inspect.getdoc(cls):
            missing.append('{0}.{1}: empty class docstring'.format(
                modname, cname))
        for mname, meth in inspect.getmembers(cls, inspect.isfunction):
            if mname.startswith('__') and mname != '__init__':
                continue
            if getattr(meth, '__module__', None) != module.__name__:
                continue
            doc = inspect.getdoc(meth) or ''
            qual = '{0}.{1}.{2}'.format(modname, cname, mname)
            if not doc.strip():
                missing.append('{0}: empty docstring'.format(qual))
            elif _has_documented_params(meth) and 'Parameters' not in doc:
                missing.append('{0}: missing Parameters section'.format(qual))
    assert not missing, 'NumPy docstring issues:\n  ' + '\n  '.join(missing)
