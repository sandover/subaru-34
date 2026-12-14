"""Compare frozen CFHT motion with a stationary point of arbitrary brightness."""
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent / "audit"
spec = importlib.util.spec_from_file_location('deep_reference', AUDIT / 'deep_reference.py')
deep_reference = importlib.util.module_from_spec(spec)
spec.loader.exec_module(deep_reference)

FORECAST_OFFSET_LIMIT = .36
STATIONARY_OFFSET_LIMIT = 2.40
STEP = .06
METRICS = ['forecast_score', 'forecast_gain', 'forecast_signed_gain',
           'shifted_gain', 'shifted_signed_gain']


def grid(limit):
    axis = np.linspace(-limit, limit, 1 + int(round(2 * limit / STEP)))
    return np.column_stack([coordinate.ravel() for coordinate in np.meshgrid(axis, axis)])


def track_grid(positions, frozen):
    if frozen:
        return positions[:, None, :]
    return positions[:, None, :] + grid(FORECAST_OFFSET_LIMIT)[None, :, :]


def signed_stationary_grid(positions):
    return np.repeat((positions.mean(axis=0) + grid(STATIONARY_OFFSET_LIMIT))[None, :, :],
                     len(positions), axis=0)


def filtered_gaussian(positions, center, width):
    """Flux-map response in the deep-reference audit's magnitude-25 units."""
    r2 = np.sum((positions - center[:, None, :])**2, axis=-1) / width[:, None]**2
    return (np.exp(-r2 / 4) - (2 / 17) * np.exp(-r2 / 34)) / (1 - 2 / 17)


def best(samples, positions, rows, signed=False):
    chosen = samples[rows]
    score = np.sum((chosen if signed else np.maximum(chosen, 0))**2, axis=0)
    i = int(np.argmax(score))
    return float(score[i]), positions[rows, i].tolist(), chosen[:, i].tolist()


def compare(moving, shifted, stationary, grids, rows):
    forecast_score, forecast_pos, forecast_flux = best(moving, grids[0], rows)
    shifted_score, shifted_pos, shifted_flux = best(shifted, grids[1], rows)
    stationary_score, stationary_pos, stationary_flux = best(stationary, grids[2], rows)
    signed_score, signed_pos, signed_flux = best(stationary, grids[2], rows, signed=True)
    return dict(
        forecast_score=forecast_score, forecast_positions=forecast_pos,
        forecast_per_frame_snr=forecast_flux,
        shifted_score=shifted_score, shifted_positions=shifted_pos, shifted_per_frame_snr=shifted_flux,
        stationary_score=stationary_score, stationary_position=stationary_pos[0],
        stationary_per_frame_snr=stationary_flux,
        signed_stationary_score=signed_score, signed_stationary_position=signed_pos[0],
        signed_stationary_per_frame_snr=signed_flux,
        forecast_gain=forecast_score - stationary_score,
        forecast_signed_gain=forecast_score - signed_score,
        shifted_gain=shifted_score - stationary_score,
        shifted_signed_gain=shifted_score - signed_score,
    )


def measure(maps, sky_positions, noise):
    xy = sky_positions / deep_reference.PIX + deep_reference.HALF
    return np.array([map_coordinates(im, [c[:,1], c[:,0]], order=3, prefilter=False)
                     for im, c in zip(maps, xy)]) / noise[:,None]


def fit_velocity(maps, noise, times, positions, selected):
    images = np.array(maps)[selected]
    midpoint = positions.mean(axis=0)

    def fit_score(parameters):
        grid = midpoint + parameters[:2] + times[selected, None] * parameters[2:]
        fluxes = measure(images, grid[:,None,:], noise[selected])
        return float(np.sum(np.maximum(fluxes, 0)**2))

    bounds = [(-1.2, 1.2)]*2 + [(-4,4)]*2
    starting = [(0, 0, -1.44, -.50), (0, 0, 0, 0), (0, 0, 1.44, .50)]
    fit = min((minimize(lambda p: -fit_score(p), init, bounds=bounds, method='L-BFGS-B')
               for init in starting), key=lambda result: result.fun)
    return dict(position_at_mean_time_arcsec=(midpoint+fit.x[:2]).tolist(),
                velocity_en_arcsec_hr=fit.x[2:].tolist(), score=-float(fit.fun))


def split_stationary(comparisons):
    both = comparisons['both']
    red, green = comparisons['red'], comparisons['green']
    return dict(forecast_score=both['forecast_score'],
                forecast_gain=both['forecast_score']-red['stationary_score']-green['stationary_score'],
                forecast_signed_gain=both['forecast_score']-red['signed_stationary_score']-green['signed_stationary_score'],
                shifted_gain=both['shifted_score']-red['stationary_score']-green['stationary_score'],
                shifted_signed_gain=both['shifted_score']-red['signed_stationary_score']-green['signed_stationary_score'])


def compact(comparisons):
    return {name: [round(values[metric], 6) for metric in METRICS]
            for name, values in comparisons.items()}


def main(cache, reference):
    forecast = deep_reference.load('forecast.json')
    plates = deep_reference.load('plates.json')
    photo = deep_reference.load('comparison.json')['frames']
    hashes = deep_reference.load('downloads.json')
    original = json.loads((AUDIT / 'deep-reference.json').read_text())
    ref_hash = hashlib.sha256(reference.read_bytes()).hexdigest()
    assert ref_hash == original['reference_sha256']
    deep, header = fits.getdata(reference, header=True)
    wcs = WCS(header).celestial
    keys = sorted((k for k in photo if forecast[k]['midpoint'].startswith('2012-07-18')),
                  key=lambda k: forecast[k]['midpoint'])
    bands = np.array([forecast[k]['filter'][0] for k in keys])
    assert np.sum(bands == 'R') == np.sum(bands == 'G') == 4
    positions = (np.array([forecast[k]['combined'] for k in keys])
                 - deep_reference.ORIGIN) * deep_reference.SCALE
    grids = [track_grid(positions, True), track_grid(positions, False),
             signed_stationary_grid(positions)]
    maps, masks, noise, widths, frames = [], [], [], [], []
    for k, band in zip(keys, bands):
        file_hash = hashlib.sha256((cache / k).read_bytes()).hexdigest()
        assert file_hash == hashes[k]
        images, usable, scatter, sigma, stamp = deep_reference.fit_frame(
            cache, k, plates[k], photo[k], deep[1 if band == 'R' else 0], wcs)
        maps.append(spline_filter(images[2]))
        masks.append(usable)
        noise.append(scatter)
        widths.append(sigma * deep_reference.PIX)
        frames.append(dict(image=k, filter=band, file_sha256=file_hash,
                           url=forecast[k]['url'], **stamp))
    noise = np.array(noise)
    widths = np.array(widths)
    red, green = bands == 'R', bands == 'G'
    indices = np.arange(len(keys))
    red_first_three = red & (indices != indices[red][-1])
    green_first_three = green & (indices != indices[green][-1])
    groups = dict(both=np.ones(len(keys), dtype=bool), red=red, green=green,
                  drop_last_both=red_first_three | green_first_three,
                  red_first_three=red_first_three, green_first_three=green_first_three)
    groups.update({f'omit_{key[:7]}': np.arange(len(keys)) != i for i, key in enumerate(keys)})
    axes = np.arange(-24, 25, 3)
    offsets = [np.array([0., 0.])] + [np.array([x,y]) for x in axes for y in axes
                                     if 8 <= np.hypot(x,y) <= 24]
    flux = np.where(bands == 'R', 10**(.4*(25-24.47)), 10**(.4*(25-25.22)))
    candidate, controls = {}, []
    injection_names = ['moving_constant', 'stationary_constant', 'stationary_variable',
                       'stationary_signed', 'two_stationary']
    times = np.array([deep_reference.Time(frame['midpoint']).mjd for frame in frames]) * 24
    times -= times.mean()
    for offset in offsets:
        relevant = positions.mean(axis=0) + offset
        x, y = np.rint(relevant / deep_reference.PIX + deep_reference.HALF).astype(int)
        if not np.array(masks)[:, y-18:y+19, x-18:x+19].all():
            continue
        samples = [measure(maps, positions_grid + offset, noise) for positions_grid in grids]
        row = dict(offset_arcsec=offset.tolist(), comparisons={})
        for name, selected in groups.items():
            row['comparisons'][name] = compare(*samples, grids, selected)
        row['comparisons']['separate_stationary_per_band'] = split_stationary(row['comparisons'])
        if not np.any(offset):
            candidate = row['comparisons']
            continue
        row['comparisons'] = compact(row['comparisons'])
        stationary = np.broadcast_to(positions.mean(axis=0), positions.shape)
        two_stationary = np.where(red[:,None], candidate['red']['stationary_position'],
                                  candidate['green']['stationary_position'])
        for name, planted_positions, relative_flux in zip(
            injection_names,
            [positions, stationary, stationary, stationary, two_stationary],
            [np.ones(len(keys)), np.ones(len(keys)), np.tile([.5, 1.5, 1.5, .5], 2),
             np.tile([.5, 1.5, -1.5, -.5], 2), np.ones(len(keys))],
        ):
            added = [s + filtered_gaussian(g, planted_positions, widths)
                     * (flux * relative_flux / noise)[:, None] for s, g in zip(samples, grids)]
            injection_fits = {group: compare(*added, grids, selected) for group, selected in groups.items()}
            injection_fits['separate_stationary_per_band'] = split_stationary(injection_fits)
            row[name] = compact(injection_fits)
        controls.append(row)

    assert candidate
    ranks = {}
    for name, observed in candidate.items():
        ranks[name] = {}
        for source in ['comparisons', *injection_names]:
            ranks[name][source] = {
                metric: sum(control[source][name][i] >= observed[metric] for control in controls)
                for i, metric in enumerate(METRICS)}
    velocities = {name: fit_velocity(maps, noise, times, positions, selected)
                  for name, selected in groups.items()}
    output = dict(reference_sha256=ref_hash, frames=frames, candidate=candidate,
                  velocities=velocities, ranks=ranks, n_controls=len(controls), metric_order=METRICS)
    print(json.dumps(output, indent=2)[:-2] + ',')
    print('  "controls": [')
    print(',\n'.join('    ' + json.dumps(row, separators=(',', ':')) for row in controls))
    print('  ]\n}')


if __name__ == '__main__':
    main(Path(sys.argv[1]), Path(sys.argv[2]))
