"""Test known July 18 motion with two separate differences of public CFHT pixels."""
import hashlib
import json
from pathlib import Path
import sys
import warnings

from astropy.io import fits
from astropy.time import Time
from astropy.wcs import FITSFixedWarning, WCS
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

HERE = Path(__file__).resolve().parent
DATA = HERE
PIXEL = .187
ORIGIN = np.array([349.0734780479, -1.8482720388])
SCALE = np.array([np.cos(np.deg2rad(ORIGIN[1])), 1]) * 3600
HALF = 165
Y, X = np.mgrid[-HALF:HALF+1, -HALF:HALF+1] * PIXEL
WORLD = ORIGIN + np.column_stack([X.ravel(), Y.ravel()]) / SCALE
FLUX = 10**(.4*(25-24.47))


def read(name):
    return json.loads((DATA / name).read_text())


def native_coordinates(wcs, plate, world):
    xy = wcs.all_world2pix(world, 0)
    x, y = ((xy - plate['center']) / 1000).T
    return xy + np.column_stack([np.ones_like(x), x, y, x*x, x*y, y*y]) @ plate['correction']


def gaussian(x, y, center, sigma):
    radius2 = (x-center[0])**2 + (y-center[1])**2
    return np.exp(-.5*radius2/sigma**2) / (2*np.pi*sigma**2)


def frame(path, forecast, plate, photo):
    data, header = fits.getdata(path, 1, header=True)
    wcs = WCS(header).celestial
    xy = native_coordinates(wcs, plate, WORLD)
    x, y = xy.T.reshape(2, *X.shape)
    x0, y0 = np.floor(np.min(xy, axis=0)).astype(int) - 8
    x1, y1 = np.ceil(np.max(xy, axis=0)).astype(int) + 9
    image = data[y0:y1, x0:x1].astype(float)
    j, i = np.rint(y-y0).astype(int), np.rint(x-x0).astype(int)
    good = ((x > 37) & (x < 2074) & (y > 5) & (y < 4606)
            & (image[j, i] > 0) & (image[j, i] < 40000))
    counts_per_unit = 10**(.4*(photo['zp']-25))
    sky = np.median(image[j, i][good])
    stamp = map_coordinates((image-sky)/counts_per_unit, [y-y0, x-x0], order=3)
    midpoint = Time(header['MJD-OBS'] + header['EXPTIME']/172800, format='mjd').isot
    return stamp, good, dict(center=(np.array(forecast['combined'])-ORIGIN)*SCALE,
                             origin=np.array([x0,y0]), x=x, y=y, native_shape=image.shape,
                             midpoint=midpoint, sigma=photo['sigma'],
                             conversion=counts_per_unit, wcs=wcs, plate=plate)


def injection(location, frame_info):
    x, y = np.indices(frame_info['native_shape'], dtype=float)[::-1] + frame_info['origin'][:,None,None]
    center = native_coordinates(frame_info['wcs'], frame_info['plate'],
                                ORIGIN + location[None,:]/SCALE)[0]
    counts = FLUX * frame_info['conversion'] * gaussian(x, y, center, frame_info['sigma'])
    x0, y0 = frame_info['origin']
    return map_coordinates(counts/frame_info['conversion'],
                           [frame_info['y']-y0, frame_info['x']-x0], order=3)


def match_width(image, other_sigma):
    return gaussian_filter(image, other_sigma, truncate=4)


def dipole_fit(difference, valid, centers, sigma):
    x, y = X - centers[:,0].mean(), Y - centers[:,1].mean()
    patch = np.hypot(x, y) < 2.5
    if not valid[patch].all():
        return None
    early, late = (gaussian(X[patch], Y[patch], center, sigma*PIXEL) * PIXEL**2
                   for center in centers)
    design = np.column_stack([late-early, np.ones(patch.sum()), x[patch], y[patch]])
    coefficients = np.linalg.lstsq(design, difference[patch], rcond=None)[0]
    return float(coefficients[0])


def score(values, median, scatter):
    return (values-median)/scatter


def summarize(s, observed):
    return dict(trials=len(s), pair_score_medians=np.median(s, axis=0).tolist(),
                positive_in_both=int(np.all(s > 0, axis=1).sum()),
                joint_at_least_candidate=int((s.min(axis=1) >= observed.min()).sum()))


def main(cache):
    warnings.filterwarnings('ignore', category=FITSFixedWarning)
    forecasts, plates = read('forecast.json'), read('plates.json')
    photo, hashes = read('comparison.json')['frames'], read('downloads.json')
    keys = sorted((k for k, row in forecasts.items() if k in photo
                   and row['midpoint'].startswith('2012-07-18') and row['filter'].startswith('R')),
                  key=lambda k: forecasts[k]['midpoint'])
    assert len(keys) == 4
    axes = np.arange(-24, 25, 3)
    offsets = [np.array([0., 0.])] + [np.array([x,y]) for x in axes for y in axes
                                     if 8 <= np.hypot(x,y) <= 24]
    actual_hashes = {k: hashlib.sha256((cache/k).read_bytes()).hexdigest() for k in keys}
    assert all(actual_hashes[k] == hashes[k] for k in keys)
    images, masks, info = zip(*(frame(cache/k, forecasts[k], plates[k], photo[k])
                                for k in keys))
    pairs = [(0,2), (1,3)]
    difference_images = []
    for early, late in pairs:
        a, b = info[early], info[late]
        sigma = np.hypot(a['sigma'], b['sigma'])
        good = gaussian_filter((masks[early] & masks[late]).astype(float), sigma) > .999
        diff = match_width(images[late], a['sigma']) - match_width(images[early], b['sigma'])
        difference_images.append((diff, good, sigma))
    trials = []
    for offset in offsets:
        row = dict(offset_arcsec=offset.tolist(), blank=[], moving=[], stationary=[])
        for (early, late), (diff, good, sigma) in zip(pairs, difference_images):
            a, b = info[early], info[late]
            centers = np.array([a['center'], b['center']]) + offset
            result = dipole_fit(diff, good, centers, sigma)
            if result is None:
                break
            row['blank'].append(result)
            if np.any(offset):
                for name, locations in [('moving', centers), ('stationary', [centers.mean(axis=0)]*2)]:
                    addition = (match_width(injection(locations[1], b), a['sigma'])
                                -match_width(injection(locations[0], a), b['sigma']))
                    row[name].append(dipole_fit(diff+addition, good, centers, sigma))
        if len(row['blank']) == 2:
            trials.append(row)
    assert trials[0]['offset_arcsec'] == [0.,0.]
    controls = np.array([row['blank'] for row in trials[1:]])
    med = np.median(controls, axis=0)
    scatter = 1.4826 * np.median(np.abs(controls-med), axis=0)
    observed = score(trials[0]['blank'], med, scatter)
    output = dict(exposures=[dict(image=k, midpoint_utc=f['midpoint'], sha256=actual_hashes[k],
                                  archive_url=forecasts[k]['url'], center_en_arcsec=f['center'].tolist())
                             for k, f in zip(keys, info)],
                  pairs=[[keys[a],keys[b]] for a,b in pairs],
                  separation_arcsec=[float(np.linalg.norm(info[b]['center']-info[a]['center'])) for a,b in pairs],
                  candidate_flux25=trials[0]['blank'], candidate_scores=observed.tolist(),
                  control_median_flux25=med.tolist(), control_scatter_flux25=scatter.tolist(),
                  control_at_least_candidate_by_pair=(controls >= trials[0]['blank']).sum(axis=0).tolist(),
                  **{name: summarize(score(np.array([row[name] for row in trials[1:]]), med, scatter), observed)
                     for name in ['blank', 'moving', 'stationary']}, trials=trials)
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == '__main__':
    main(Path(sys.argv[1]))
