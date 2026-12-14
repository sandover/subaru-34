"""Compare the selected peak with the 21-position orbit at the header time."""
import json
import sys
from pathlib import Path

import numpy as np
from astropy.time import Time

from measure import read_images

root = Path(sys.argv[2]).resolve()
sys.path.insert(0, str(root))
import orbit

state = json.loads((root / 'results/orbit.json').read_text())['first_21']
h, wcs, _, _ = read_images(sys.argv[1])
utc = Time(h['DATE-AVG'], scale=h['TIMESYS'].lower()).utc
track = dict(t=utc.mjd, station='T09', radec=[350.5527, -1.3847])
times, observer, *_ = orbit.geometry([track], orbit.sites(root / 'data/sites.txt'))
epoch = state['epoch_mjd_tdb']
project = orbit.integrator(epoch, np.r_[times-epoch, 0.], np.vstack((observer,[0.,0.,0.])), 1.)
x,y,z = project(np.array(state['state_au_au_per_day']))[0]
ra = np.degrees(np.arctan2(y,x)) % 360
dec = np.degrees(np.arcsin(z))
pred = np.array(wcs.world_to_pixel_values(ra, dec))
peak = json.loads(Path('measurement.json').read_text())['peak_xy_zero_based']
print(utc.isot, round(ra,8), round(dec,8), pred.round(3), round(np.linalg.norm(pred-peak)*0.168,3))
