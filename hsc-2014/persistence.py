"""Exploratory fixed-position photometry before reference subtraction."""
import csv
import sys
import tarfile
from pathlib import Path

import numpy as np
from astropy.io import fits

# Evaluate the winning pixel and translated copies. Never recenter on other dates.
y, x = np.mgrid[-10:11,-10:11]
r = np.hypot(x,y)
core, sky = r <= 3, (r >= 6) & (r <= 10)
grid = np.arange(-240,241,30)
dx, dy = np.meshgrid(grid,grid)
out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow(['visit','utc_date','aperture_flux','control_scatter','relative_score','other_apertures','as_bright'])
with tarfile.open(sys.argv[1]) as archive:
    for member in archive:
        if 'warps-HSC-Y-' not in member.name or not member.name.endswith('.fits'):
            continue
        with fits.open(archive.extractfile(member), memmap=False) as h:
            idx = (267+dy.ravel()[:,None,None]+y,267+dx.ravel()[:,None,None]+x)
            data = h[1].data[idx].astype(float)
            reject = sum(1 << i for k,i in h[2].header.items()
                         if k.startswith('MP_') and k not in ('MP_DETECTED','MP_DETECTED_NEGATIVE'))
            bad = (h[2].data[idx] & reject != 0) | ~np.isfinite(h[3].data[idx]) | (h[3].data[idx]<=0)
            data[bad] = np.nan
            ok = np.isfinite(data[:,core]).all(axis=1) & (np.isfinite(data[:,sky]).mean(axis=1)>.8)
            center = len(ok)//2
            if not ok[center]:
                continue
            good = data[ok]
            flux = good[:,core].sum(axis=1)-core.sum()*np.nanmedian(good[:,sky],axis=1)
            j = ok[:center].sum()
            controls = np.delete(flux,j)
            zero = np.median(controls)
            scatter = 1.4826*np.median(abs(controls-zero))
            out.writerow([Path(member.name).stem.split('-')[-1],h[0].header['DATE-AVG'][:10],
                          round(flux[j],3),round(scatter,3),round((flux[j]-zero)/scatter,2),
                          len(controls),sum(controls>=flux[j])])
