"""Check detector masks around both forecasts in individual PDR2 CORR files."""
import csv
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

with Path(__file__).with_name('predictions.csv').open() as stream:
    forecasts = {int(r['archive_id'][4:-2]): r for r in csv.DictReader(stream)}

out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow(['visit','midpoint_utc','branch','x','y','half_width_pixels','pixels',
              'bad','interpolated','no_data','clear_of_all_three','mask_values'])
for visit in (6428,6444,7186,7254):
    r = forecasts[visit]
    with fits.open(Path(sys.argv[1]) / f'CORR-{visit:07}-009.fits') as h:
        assert h[0].header['EXPTIME'] == float(r['seconds'])
        assert h[0].header['FILTER'].lower() == r['filter'][-1].lower()
        utc = Time(h[0].header['DATE-AVG'],scale=h[0].header['TIMESYS'].lower()).utc
        wcs = WCS(h[1].header)
        mask = h[2].data.astype(int)
        assert mask.shape == (4176,2048)
        for branch in ('all','no_2021'):
            x,y = map(float,wcs.world_to_pixel_values(float(r[branch+'_ra_deg']),float(r[branch+'_dec_deg'])))
            for width in (10,30,64):
                patch = mask[round(y)-width:round(y)+width+1,round(x)-width:round(x)+width+1]
                assert patch.size == (2*width+1)**2
                flags = np.stack([(patch & (1 << h[2].header['MP_'+k]))!=0
                                  for k in ('BAD','INTRP','NO_DATA')])
                out.writerow([visit,utc.isot,branch,round(x,2),round(y,2),width,patch.size,
                              *flags.sum(axis=(1,2)),(~flags.any(axis=0)).sum(),
                              ' '.join(map(str,np.unique(patch)))])
