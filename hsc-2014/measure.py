"""Screen visit 6436. Run python measure.py path/to/arch-*.tar > measurement.json."""
import csv
import json
import sys
import tarfile
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter


def read_images(path):
    # Use the common 27-mag warp calibration, not per-detector SRC_FLUXMAG0.
    references = {}
    with tarfile.open(path) as archive:
        for member in archive:
            if 'warps-HSC-Y-' not in member.name or not member.name.endswith('.fits'):
                continue
            visit = int(Path(member.name).stem.split('-')[-1])
            with fits.open(archive.extractfile(member), memmap=False) as hdus:
                h = hdus[0].header
                if h['DATE-AVG'].startswith('2014') and visit != 6436:
                    continue
                assert h['FILTER'].lower() == 'y'
                assert np.isclose(h['FLUXMAG0'], 10**10.8)
                image, mask, variance = hdus[1:4]
                w = WCS(image.header)
                if visit == 6436:
                    target_header, wcs = h, w
                invalid = sum(1 << idx for key, idx in mask.header.items()
                              if key.startswith('MP_') and key not in ('MP_DETECTED', 'MP_DETECTED_NEGATIVE'))
                good = ((mask.data & invalid) == 0) & np.isfinite(variance.data) & (variance.data > 0)
                data = np.where(good, image.data, np.nan).astype(float)
                if visit == 6436:
                    target = data
                elif np.isfinite(data).any():
                    references[visit] = (w, data)
    for w, data in references.values():
        assert data.shape == target.shape
        corners = [[0, 0], [535, 535], [0, 535], [535, 0]]
        assert np.allclose(wcs.world_to_pixel_values(*w.pixel_to_world_values(*np.array(corners).T)),
                           np.array(corners).T, atol=1e-4, rtol=0)
    refs = np.stack([references[v][1] for v in sorted(references)])
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', 'All-NaN slice encountered')
        diff = target - np.nanmedian(refs, axis=0)
    diff[np.isfinite(refs).sum(axis=0) < 3] = np.nan
    return target_header, wcs, diff, sorted(references)


def screen(path):
    h, wcs, diff, refs = read_images(path)
    with Path(__file__).with_name('predictions.csv').open() as f:
        row = next(r for r in csv.DictReader(f) if r['archive_id'] == 'HSCA00643600')
    actual = Time(h['DATE-AVG'], scale=h['TIMESYS'].lower()).utc
    branches = ('all', 'no_2021')
    xy = np.array([wcs.world_to_pixel_values(float(row[k+'_ra_deg']), float(row[k+'_dec_deg']))
                   for k in branches])
    y, x = np.indices(diff.shape)
    distances = np.array([np.hypot(x-a, y-b) for a,b in xy])
    sigma = 2
    smoothed = gaussian_filter(np.nan_to_num(diff), sigma, mode='constant')
    valid = gaussian_filter(np.isfinite(diff).astype(float), sigma, mode='constant') > 0.999
    background = smoothed[valid & (distances.min(axis=0) > 30)]
    zero = np.median(background)
    noise = 1.4826 * np.median(abs(background-zero))
    sn = (smoothed-zero)/noise
    radius = 1.3/0.168
    iy, ix = np.where(distances.min(axis=0) <= radius)
    total_pixels = len(iy)
    usable = valid[iy, ix]
    iy, ix = iy[usable], ix[usable]
    shifts = []
    for dx in range(-240, 241, 30):
        for dy in range(-240, 241, 30):
            if (dx or dy) and valid[iy+dy, ix+dx].all():
                shifts.append(sn[iy+dy, ix+dx])
    controls = np.stack(shifts)
    maxima = controls.max(axis=1)
    threshold = np.sort(maxima)[int(0.99*len(maxima))]
    score = sn[iy, ix]
    peak = score.argmax()
    lower = int((maxima < score[peak]).sum())
    checks = {}
    # Plant a unit-flux Gaussian in every comparison patch at the all prediction.
    # Linearity lets us add the smoothed response directly to each search.
    star = np.exp(-0.5*(distances[0]/sigma)**2)
    response = gaussian_filter(star/star.sum(), sigma)[iy, ix]/noise
    for mag in [23, 24, 25]:
        flux = h['FLUXMAG0'] * 10**(-0.4*mag)
        planted = controls + flux*response
        recovered = ((planted.max(axis=1) > threshold) & (planted.max(axis=1) >= 5)
                     & (distances[0, iy, ix][planted.argmax(axis=1)]*0.168 <= 0.6))
        checks[mag] = dict(flux=flux, recovered=int(recovered.sum()),
                           median_peak_sigma=float(np.median(planted.max(axis=1))))
    return dict(visit=6436, filter=h['FILTER'], seconds=h['EXPTIME'],
                header_average_utc=actual.isot, frozen_utc=row['assumed_midpoint_utc'],
                header_minus_frozen_seconds=round((actual-Time(row['assumed_midpoint_utc'])).sec,4),
                fluxmag0=h['FLUXMAG0'], reference_visits=refs, valid_background_pixels=len(background),
                smoothed_mad_sigma=noise, search_pixels=len(iy), total_search_pixels=total_pixels, controls=len(maxima), controls_lower=lower,
                must_exceed_for_99_percent=threshold, peak_sigma=score[peak],
                peak_xy_zero_based=[int(ix[peak]),int(iy[peak])],
                branches={k:dict(center_xy_zero_based=xy[j].tolist(),
                                 peak_sigma=score[distances[j,iy,ix]<=radius].max(),
                                 distance_to_global_peak_arcsec=0.168*distances[j,iy[peak],ix[peak]])
                          for j,k in enumerate(branches)},
                passed=bool(score[peak]>=5 and score[peak]>threshold), injections=checks)


if __name__ == '__main__':
    print(json.dumps(screen(sys.argv[1]), indent=2, allow_nan=False))
