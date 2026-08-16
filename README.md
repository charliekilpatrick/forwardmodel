# fmphot

[![Build and Test](https://github.com/charliekilpatrick/forwardmodel/actions/workflows/build-test.yml/badge.svg?branch=dev)](https://github.com/charliekilpatrick/forwardmodel/actions/workflows/build-test.yml)

Forward-model photometry for Spitzer/IRAC and JWST/NIRCam.

## Install

Create a conda environment named `fmphot` and install this package from `pyproject.toml`:

```bash
conda create -n fmphot python=3.12 -y
conda activate fmphot
pip install -e .
```

This provides the `fmphot`, `fmphot-download` (also `download_spitzer`), and `fmphot-clean` entry points. All three take the same options (`--base-dir`, `--ra`, `--dec`, `--band`, …). Positional `[base-dir] [ra] [dec]` still works.

Each reduction writes `fmphot.yaml` in the data directory (target, run, model, and per-frame lists). Instrument defaults are not repeated there.

Packaged PRFs, PSFs, and calibration files are imported through `fmphot.data`:

```python
from fmphot.data import get_prf, load_pixel_area_map, load_bad_pixels
prf = get_prf(2, 5)                 # IRAC Ch2, version 5
pam = load_pixel_area_map()         # identity 256x256 PAM
pixels = load_bad_pixels()          # extra bad pixels (may be empty)
```

## Run

Download on-target IRAC CBCDs (plus `cbunc` and `bimsk`) from SHA/IBE into `--base-dir/rawdata` and sort them into `utYYMMDD/<band>/`. Frames that do not contain the input coordinates are not kept:

```bash
fmphot-download --base-dir /data/ckilpatrick/spitzer/2017gfo/ch1 \
    --ra 13:09:48.082 --dec -23:22:53.28 \
    --band ch1 --object AT2017gfo
```

Or reduce data that is already on disk (same flags; positionals are still accepted):

```bash
fmphot --base-dir /path/to/data \
    --ra 13:09:48.082 --dec -23:22:53.28 \
    --band ch2 --object AT2017gfo --instrument irac \
    --science-epochs ut170929 ut171030 \
    --template-epochs ut180508 ut191115
```

```bash
fmphot /path/to/data 13:09:48.082 -23:22:53.28 \
    --band ch2 --object AT2017gfo --instrument irac \
    --science-epochs ut170929 ut171030 \
    --template-epochs ut180508 ut191115
```

Pass `--download` to `fmphot` to fetch and organize before the rest of the pipeline. `--data-date-range` limits which SHA rows are retrieved.

IRAC fits the galaxy spline on template frames only (linear solve after dithers are locked), then measures SN amplitudes at `--ra/--dec` (linear solve, covariance and µJy fluxes in `results.txt`) on science frames. Use the transient coordinates, not the host nucleus. Leave `--fit-galaxy-on-all` off so the spline cannot absorb the SN.

Analysis code lives under `fmphot.analysis.photometry`, `fmphot.analysis.subtractions`, and `fmphot.analysis.preprocess`.

```bash
fmphot-clean --base-dir /path/to/data
```
