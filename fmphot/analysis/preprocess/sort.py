"""Group raw CBCDs/CRFs into ``utYYMMDD/<band>/`` epoch directories."""
import glob
from astropy.io import fits
import numpy as np
import os
import shutil
import copy
import pprint
from astropy.time import Time

import warnings
warnings.filterwarnings('ignore')

def sort_files_irac(indir, channel='ch1', objname=None, one_epoch=False,
    include_epochs=None):
    """Copy IRAC CBCDs from ``rawdata/`` into epoch directories.

    Frames within 20 days are grouped. Zero-points are written when
    ``BUNIT`` is ``MJy/sr``.

    Parameters
    ----------
    indir : str
        Reduction root containing ``rawdata/``.
    channel : str, optional
        Destination band subdirectory.
    objname : str, optional
        Object name written into headers.
    one_epoch : bool, optional
        If True, put every frame in a single group.
    include_epochs : sequence of str, optional
        If set, only these ``utYYMMDD`` directories are written.
    """

    dr = os.path.join(indir, 'rawdata')
    objs = []
    mjds = []
    files = []

    groups = []

    fls = glob.glob(os.path.join(dr, '*_cbcd.fits'))
    fls.sort()

    i=0
    for fl in fls:
        f = fits.open(fl, mode='update')
        h = f[0].header
        
        obj = h['OBJECT']
        if objname:
            obj = objname

        mjd = h['MJD_OBS']

        chnl = str(h['CHNLNUM']).strip()
        if not chnl.lower().startswith('ch'):
            f[0].header['CHNLNUM']='Ch'+chnl
        f[0].header['MJD']=h['MJD_OBS']

        if h['BUNIT']=='MJy/sr':
            convert_factor = 1.0e6 / (180 / np.pi * 3600)**2
            pixscale = np.sqrt(h['CD1_1']**2+h['CD1_2']**2) * 3600
            zpt = -2.5 * np.log10(convert_factor * pixscale**2 / 3631)

            f[0].header['ZPTPSCAL']=pixscale
            f[0].header['ZPTMAG']=zpt

        mjds = [g['mjds'] for g in groups]
        new_group=True
        for j,m in enumerate(mjds):
            if ((np.min(m) > mjd - 20. and np.min(m) < mjd + 20.) or one_epoch):
                groups[j]['idx'].append(i)
                groups[j]['mjds'].append(mjd)
                groups[j]['files'].append(fl)
                new_group=False
                break

        if new_group:
            group = {}
            group['idx']=[i]
            group['mjds']=[mjd]
            group['files']=[fl]
            groups.append(group)

        f.close()
        i += 1

    print('There are {0} groups'.format(len(groups)))

    # Sort in order of ascending MJD
    groups = sorted(groups, key=lambda x: np.min(x['mjds']))

    include = None
    if include_epochs:
        include = set(os.path.basename(str(e).rstrip('/'))
            for e in include_epochs)

    for i,group in enumerate(groups):
        t0 = Time(np.min(group['mjds']), format='mjd')
        newbasedir_name = t0.datetime.strftime('ut%y%m%d')
        if include and newbasedir_name not in include:
            print(f'Skipping group {i} ({newbasedir_name})')
            continue
        newbasedir = os.path.join(indir, newbasedir_name, channel)
        if not os.path.exists(newbasedir):
            os.makedirs(newbasedir)

        print(f'Copying files for group {i}')

        for file in group['files']:
            maskfile = file.replace('cbcd.fits','bimsk.fits')
            uncrfile = file.replace('cbcd.fits','cbunc.fits')

            shutil.copyfile(file, os.path.join(newbasedir,
                os.path.basename(file)))
            shutil.copyfile(maskfile, os.path.join(newbasedir,
                os.path.basename(maskfile)))
            shutil.copyfile(uncrfile, os.path.join(newbasedir,
                os.path.basename(uncrfile)))

def sort_files_nircam(indir, channel='f200w', objname=None, one_epoch=False,
    include_epochs=None):
    """Split NIRCam CRFs into science, mask, and uncertainty FITS files.

    Frames within 5 days are grouped.

    Parameters
    ----------
    indir : str
        Reduction root containing ``rawdata/``.
    channel : str, optional
        Destination filter subdirectory.
    objname : str, optional
        Object name written into headers.
    one_epoch : bool, optional
        If True, put every frame in a single group.
    include_epochs : sequence of str, optional
        If set, only these ``utYYMMDD`` directories are written.
    """

    dr = os.path.join(indir, 'rawdata')
    objs = []
    mjds = []
    files = []

    groups = []

    fls = glob.glob(os.path.join(dr, '*_crf.fits'))
    fls.sort()

    i=0
    for fl in fls:
        f = fits.open(fl, mode='update')
        h = copy.copy(f[0].header)

        for key in f['SCI'].header.keys():
            if key in f['SCI'].header.keys():
                try:
                    h[key] = f['SCI'].header[key]
                except ValueError:
                    continue
        
        obj = h['TARGNAME']
        if objname:
            obj = objname

        mjd = h['EXPSTART']

        h['MJD']=h['EXPSTART']
        h['MJD_OBS']=h['EXPSTART']

        print(fl)

        if h['BUNIT']=='MJy/sr':
            convert_factor = 1.0e6 / (180 / np.pi * 3600)**2
            pixscale = np.sqrt(h['CD1_1']**2 + h['CD1_2']**2) * 3600
            zpt = -2.5 * np.log10(convert_factor * pixscale**2 / 3631)

            h['ZPTPSCAL']=pixscale
            h['ZPTMAG']=zpt

        f[0].header = h

        mjds = [g['mjds'] for g in groups]
        new_group=True
        for j,m in enumerate(mjds):
            if ((np.min(m) > mjd - 5. and np.min(m) < mjd + 5.) or one_epoch):
                groups[j]['idx'].append(i)
                groups[j]['mjds'].append(mjd)
                groups[j]['files'].append(fl)
                new_group=False
                break

        if new_group:
            group = {}
            group['idx']=[i]
            group['mjds']=[mjd]
            group['files']=[fl]
            groups.append(group)

        f.close()

    print('There are {0} groups'.format(len(groups)))

    # Sort in order of ascending MJD
    groups = sorted(groups, key=lambda x: np.min(x['mjds']))

    include = None
    if include_epochs:
        include = set(os.path.basename(str(e).rstrip('/'))
            for e in include_epochs)

    for i,group in enumerate(groups):
        t0 = Time(np.min(group['mjds']), format='mjd')
        newbasedir_name = t0.datetime.strftime('ut%y%m%d')
        if include and newbasedir_name not in include:
            print(f'Skipping group {i} ({newbasedir_name})')
            continue
        newbasedir = os.path.join(indir, newbasedir_name, channel)
        if not os.path.exists(newbasedir):
            os.makedirs(newbasedir)

        print(f'Creating files for group {i}')

        for file in group['files']:

            scifile = os.path.basename(file).replace('_crf.fits','_sci.fits')
            mskfile = os.path.basename(file).replace('_crf.fits','_msk.fits')
            ucrfile = os.path.basename(file).replace('_crf.fits','_unc.fits')

            hdu = fits.open(file, mode='readonly')

            primary_header = hdu['PRIMARY'].header

            scih = primary_header
            for key in hdu[1].header.keys():
                if key in hdu[1].header.keys():
                    try:
                        scih[key] = hdu[1].header[key]
                    except ValueError:
                        continue

            scihdu = fits.PrimaryHDU()
            scihdu.data = hdu[1].data
            scihdu.header = scih
            scihdu.writeto(os.path.join(newbasedir, scifile), overwrite=True,
                output_verify='silentfix')

            mskh = primary_header
            for key in hdu[3].header.keys():
                if key in hdu[3].header.keys():
                    try:
                        mskh[key] = hdu[3].header[key]
                    except ValueError:
                        continue

            mskhdu = fits.PrimaryHDU()
            mskhdu.data = hdu[3].data
            mskhdu.header = mskh
            mskhdu.writeto(os.path.join(newbasedir, mskfile), overwrite=True,
                output_verify='silentfix')

            ucrh = primary_header
            for key in hdu[2].header.keys():
                if key in hdu[2].header.keys():
                    try:
                        ucrh[key] = hdu[2].header[key]
                    except ValueError:
                        continue

            ucrhdu = fits.PrimaryHDU()
            ucrhdu.data = hdu[2].data
            ucrhdu.header = ucrh
            ucrhdu.writeto(os.path.join(newbasedir, ucrfile), overwrite=True,
                output_verify='silentfix')
