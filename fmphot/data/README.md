# Packaged data

All packaged calibration and PSF/PRF files live under `fmphot/data/`.
Import them through `fmphot.data` rather than hard-coding paths.

```
fmphot/data/
  catalog.json                 Inventory and metadata for every product
  calibration/
    pixel_area_map.json        Identity PAM spec (256x256 ones; not a FITS)
    bad_pixels.txt             Extra bad-pixel list (x y, 1-indexed; may be empty)
  irac/prf/ch1/                5x-oversampled IRAC channel-1 PRFs
  irac/prf/ch2/                5x-oversampled IRAC channel-2 PRFs
  nircam/psf/                  NIRCam PSF models (WebbPSF)
```

IRAC PRF versions: `os5_vN.fits` is oversample=5, version N.
Version 5 is spatially varying (`_base` plus `_dx` / `_dy`).

```python
from fmphot.data import get_prf, load_pixel_area_map, load_bad_pixels
prf = get_prf(2, 5)
pam = load_pixel_area_map()
```
