"""Find the strongest stellar profile in a fixed sky box on each July 18 chip."""

import hashlib
import json
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import map_coordinates

warnings.simplefilter("ignore", FITSFixedWarning)
here = Path(__file__).resolve().parent
input_dir = here.parent
catalog = np.genfromtxt(input_dir / "ps1.csv", delimiter=",", names=True)
origin = {"R": [349.07348, -1.84827], "G": [349.07382, -1.84815]}
plant_mag = {"R": 24.47, "G": 25.22}
v, u = np.mgrid[-12:13, -12:13].reshape(2, -1)
plane = np.column_stack((u, v, np.ones_like(u)))


grid = np.linspace(-1.3, 1.3, 53)
en = np.stack(np.meshgrid(grid, grid), axis=-1).reshape(-1, 2)


def read(file):
    return json.loads((input_dir / file).read_text())


def basis(xy):
    a, b = (xy / 1000).T
    return np.column_stack((np.ones_like(a), a, b, a * a, a * b, b * b))


def star_data(im, wcs, band, old):
    """Locate and remeasure reference stars before fitting the final plate."""
    mag = catalog[band.lower() + "MeanPSFMag"]
    use = (
        (mag > 16)
        & (mag < 21.7)
        & (abs(catalog["iMeanPSFMag"] - catalog["iMeanKronMag"]) < 0.23)
    )
    sky = np.column_stack((catalog["raMean"][use], catalog["decMean"][use]))
    ref = wcs.all_world2pix(sky, 0)
    hold = np.arange(len(ref)) % 4 == 0  # same split as plates.py
    B = basis(ref - old["center"])
    start = ref + B @ old["correction"]
    x, y = start.T
    ok = (x > 48) & (x < 2065) & (y > 15) & (y < 4597)
    ref, B, hold, start, mag = (a[ok] for a in (ref, B, hold, start, mag[use]))
    x, y = np.rint(start).astype(int).T
    cut = im[y[:, None] + v, x[:, None] + u].astype(float)
    clean = (cut.min(1) > 0) & (cut.max(1) < 45000)
    cut -= np.median(cut[:, u * u + v * v > 90], axis=1)[:, None]
    dx, dy = (start - np.column_stack((x, y))).T
    for _ in range(8):
        rad2 = (u - dx[:, None]) ** 2 + (v - dy[:, None]) ** 2
        weights = cut * np.exp(-rad2 / 10)
        dx, dy = (weights @ np.column_stack((u, v)) / weights.sum(1)[:, None].clip(1)).T
    measured = np.column_stack((x + dx, y + dy))
    flux = (cut * (rad2 < 64)).sum(1)
    clean &= (flux > 0) & (np.hypot(dx, dy) < 4)
    return ref, B, hold, start, measured, clean, mag, flux, cut, dx, dy


def calibrate(im, wcs, band, old):
    ref, B, hold, start, measured, clean, mag, flux, cut, dx, dy = star_data(im, wcs, band, old)
    residual = measured - start
    for radius in (2, 1.4, 1):
        train = clean & ~hold & (np.linalg.norm(residual, axis=1) < radius)
        co = np.linalg.lstsq(B[train], (measured - ref)[train], rcond=None)[0]
        residual = measured - ref - B @ co

    def project(sky):
        xy = wcs.all_world2pix(sky, 0)
        return xy + basis(xy - old["center"]) @ co

    base = np.array(origin[band])
    scale = 3600 * np.array([np.cos(np.deg2rad(base[1])), 1])
    center = project([base])[0]
    jac = (project(base + np.eye(2) / scale) - center).T
    check = residual[clean & hold] @ np.linalg.inv(jac).T
    zero = mag + 2.5 * np.log10(flux.clip(1))
    zp = np.median(zero[train])
    # Normalize the stack by the eight-pixel aperture used for the zero point.
    stamps = []
    for i in np.where(train & (abs(zero - zp) < 0.3))[0]:
        stamps.append(
            map_coordinates(cut[i].reshape(25, 25), [12 + v + dy[i], 12 + u + dx[i]])
            / flux[i]
        )
    profile = np.median(stamps, axis=0)
    profile[u * u + v * v > 100] = 0
    profile /= profile[u * u + v * v < 64].sum()
    stats = {
        "stars": int(train.sum()),
        "psf_stars": len(stamps),
        "zp": zp,
        "held_out_en_arcsec": check.tolist(),
        "correction_px": co.tolist(),
    }
    return center, jac, scale, profile.reshape(25, 25), stats


def scatter(a):
    return 1.4826 * np.median(abs(a - np.median(a)))


def peaks(psfs, patches, sky):
    """Return best-fit sky positions, peak scores and fitted counts."""
    models = psfs - (psfs @ np.linalg.pinv(sky).T) @ sky.T
    norm = np.linalg.norm(models, axis=1)
    scores = patches @ (models / norm[:, None]).T
    peak = scores.argmax(1)
    heights = scores[np.arange(len(scores)), peak]
    xy = en[peak].copy()
    for axis, step in enumerate((1, len(grid))):
        rows = np.where(abs(xy[:, axis]) < 1.3)[0]
        left = scores[rows, peak[rows] - step]
        right = scores[rows, peak[rows] + step]
        xy[rows, axis] += 0.025 * (right - left) / (2 * heights[rows] - left - right)
    return xy, scores, heights, heights / norm[peak]


def measure(file, band, old):
    assert (
        hashlib.sha256(file.read_bytes()).hexdigest()
        == read("downloads.json")[file.name]
    )
    im, h = fits.getdata(file, 1, header=True)
    mid = Time(h["MJD-OBS"] + h["EXPTIME"] / 172800, format="mjd", scale="utc")
    center, jac, scale, profile, stats = calibrate(im, WCS(h), band, old)
    x, y = np.rint(center).astype(int)
    by, bx = np.mgrid[-14:15, -14:15].reshape(2, -1) * 27
    good = (
        (np.hypot(by, bx) > 40)
        & (x + bx > 48)
        & (x + bx < 2065)
        & (y + by > 15)
        & (y + by < 4597)
    )
    cuts = im[y + by[good, None] + v, x + bx[good, None] + u].astype(float)
    # Omit bad pixels and conspicuously bright neighbors from the comparison set.
    cuts -= np.median(cuts, axis=1)[:, None]
    rms = scatter(cuts)
    cuts = cuts[np.max(abs(cuts), axis=1) < 10 * rms]
    target = im[y + v, x + u].astype(float)
    target -= np.median(target)

    def profiles(offsets):
        a, b = (offsets @ jac.T + center - [x, y]).T
        return map_coordinates(profile, [12 + v - b[:, None], 12 + u - a[:, None]])

    psfs = profiles(en)
    # Project out the sky plane and maximize the improvement in squared residuals.
    rng = np.random.default_rng(int(file.name[:7]))
    truth = rng.uniform(-0.8, 0.8, size=(len(cuts), 2))
    amplitude = 10 ** (0.4 * (stats["zp"] - plant_mag[band]))
    plants = cuts + amplitude * profiles(truth)
    xy, scores, heights, counts = peaks(psfs, np.vstack((target, cuts, plants)), plane)
    noise = scatter(scores[1 : 1 + len(cuts), len(en) // 2])
    snr = heights / noise
    curved = np.column_stack((plane, u * u, u * v, v * v))
    alt, *_ = peaks(psfs, target[None, :], curved)
    error = xy[-len(cuts) :] - truth
    recovered = np.linalg.norm(error, axis=1) < 0.4
    matched = error[recovered]
    sigma = np.quantile(abs(matched), 0.68, axis=0)
    plate = np.quantile(np.abs(stats["held_out_en_arcsec"]), 0.68, axis=0)
    reasons = []
    if max(abs(xy[0])) >= 1.3:
        reasons.append("edge")
    if snr[0] < 4:
        reasons.append("peak below four")
    if recovered.mean() < 2 / 3:
        reasons.append("low recovery")
    result = {
        "file": file.name,
        "band": band,
        "utc": mid.isot,
        "mjd": mid.mjd,
        "radec_deg": (origin[band] + xy[0] / scale).tolist(),
        "offset_en": xy[0].tolist(),
        "snr": snr[0],
        "reject": reasons,
        "controls": len(cuts),
        "stronger": int((snr[1 : len(cuts) + 1] >= snr[0]).sum()),
        "recovered": int(recovered.sum()),
        "sigma_match": sigma.tolist(),
        "sigma_plate": plate.tolist(),
        "sigma_en_arcsec": np.hypot(sigma, plate).tolist(),
        "median_bias_en": np.median(matched, axis=0).tolist(),
        "quadratic_shift_en": (alt[0] - xy[0]).tolist(),
        "peak_adu": counts[0],
        "plant_adu": amplitude,
        "max_abs_pixel_sigma": max(abs(target)) / rms,
        "calibration": stats,
    }
    print(
        file.name,
        mid.isot,
        result["radec_deg"],
        round(snr[0], 2),
        result["stronger"],
        len(cuts),
        round(recovered.mean(), 2),
        np.round(plate, 3),
        np.round(result["sigma_en_arcsec"], 3),
        reasons,
        flush=True,
    )
    return result


if __name__ == "__main__":
    forecast = read("forecast.json")
    rows = [
        measure(Path(sys.argv[1]) / name, forecast[name]["filter"][0], p)
        for name, p in read("plates.json").items()
        if forecast[name]["midpoint"].startswith("2012-07-18")
    ]
    (here / "results.json").write_text(
        json.dumps(rows, indent=2, allow_nan=False) + "\n"
    )
