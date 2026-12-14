"""Find a peak independently on each 2019 DECam frame. See plan.md."""

import csv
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

warnings.filterwarnings("ignore", category=FITSFixedWarning)
here = Path(__file__).resolve().parent

with (here / "gaia.csv").open() as src:
    stars = np.array(
        [
            [float(r[k] or 0) for k in ("ra", "dec", "pmra", "pmdec")]
            for r in csv.DictReader(src)
        ]
    )

# Pixel patches and angular search positions, east first.
v, u = np.mgrid[-16:17, -16:17].reshape(2, -1)
sky = np.column_stack([u, v, np.ones_like(u)])
grid = np.linspace(-2.2, 2.2, 45)
offsets = np.stack(np.meshgrid(grid, grid), axis=-1).reshape(-1, 2)


def scatter(a):
    return 1.4826 * np.median(abs(a - np.median(a)))


def basis(xy):
    x, y = ((xy - [1024, 2048]) / [1024, 2048]).T
    return np.column_stack((1 + 0 * x, x, y, x * x, y * y, x * y))


def calibrate(image, wcs, epoch, origin, scale):
    """Derive the sky correction and a stellar profile from the detector itself."""
    coords = stars[:, :2].copy()
    coords += stars[:, 2:] * ((epoch - 57388.0) / 365.25 / 3.6e6)
    coords[:, 0] = stars[:, 0] + (coords[:, 0] - stars[:, 0]) / np.cos(
        np.deg2rad(stars[:, 1])
    )
    pred = wcs.all_world2pix(coords, 0, quiet=True)
    pred = pred[((pred > 20) & (pred < np.array(image.shape[::-1]) - 20)).all(axis=1)]
    x, y = np.rint(pred).astype(int).T
    cuts = image[y[:, None] + v, x[:, None] + u].astype(float)
    cuts -= np.median(cuts[:, u * u + v * v > 100], axis=1)[:, None]
    noise = scatter(cuts[np.isfinite(cuts)])
    clean = np.isfinite(cuts).all(1) & (cuts.max(1) < 35000)
    dx, dy = (pred - np.column_stack([x, y])).T
    for _ in range(10):
        r2 = (u - dx[:, None]) ** 2 + (v - dy[:, None]) ** 2
        weighted = cuts * np.exp(-r2 / 14)
        dx, dy = (
            weighted @ np.column_stack([u, v]) / weighted.sum(1)[:, None].clip(1)
        ).T
    flux = (cuts * (r2 < 64)).sum(1)
    clean &= (flux > 50 * noise * np.sqrt(64 * np.pi)) & (np.hypot(dx, dy) < 4)
    residual = np.column_stack([x + dx, y + dy]) - pred
    design = basis(pred)
    hold = np.arange(len(pred)) % 4 == 0
    selected = clean & ~hold
    for limit in [2, 1, 0.6, 0.4]:
        coef = np.linalg.lstsq(design[selected], residual[selected], rcond=None)[0]
        selected &= np.linalg.norm(residual - design @ coef, axis=1) < limit
    assert selected.sum() >= 12 and (clean & hold).sum() >= 3
    coef = np.linalg.lstsq(design[selected], residual[selected], rcond=None)[0]

    def project(direction):
        raw = wcs.all_world2pix(direction, 0)
        return raw + basis(raw) @ coef

    center = project([origin])[0]
    jac = (project(origin + np.eye(2) / scale) - center).T
    held = (residual - design @ coef)[clean & hold] @ np.linalg.inv(jac).T
    stamps = [
        map_coordinates(cuts[i].reshape(33, 33), [16 + v + dy[i], 16 + u + dx[i]])
        / flux[i]
        for i in np.where(selected)[0]
    ]
    profile = np.median(stamps, axis=0)
    profile[u * u + v * v > 100] = 0
    profile /= profile[u * u + v * v < 64].sum()
    return center, jac, profile.reshape(33, 33), held, len(stamps), project


def peaks(psfs, patches):
    models = psfs - (psfs @ np.linalg.pinv(sky).T) @ sky.T
    norms = np.linalg.norm(models, axis=1)
    scores = patches @ (models / norms[:, None]).T
    peak = scores.argmax(1)
    height = scores[np.arange(len(scores)), peak]
    xy = offsets[peak].copy()
    for axis, step in enumerate([1, len(grid)]):
        ids = np.where(abs(xy[:, axis]) < 2.2)[0]
        left = scores[ids, peak[ids] - step]
        right = scores[ids, peak[ids] + step]
        xy[ids, axis] += 0.05 * (right - left) / (2 * height[ids] - left - right)
    return xy, height, scores[:, len(offsets) // 2], height / norms[peak]


def single(cache, entry, origin, flux, translations=None):
    path = cache / entry["file"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == entry["sha256"]
    with fits.open(path) as hdus:
        primary, h = hdus[0].header, hdus[1].header
        image = hdus[1].data
    assert primary["EXPNUM"] == entry["exp"]
    mid = Time(
        primary["MJD-OBS"] + primary["EXPTIME"] / 172800, format="mjd", scale="utc"
    )
    mid.precision = 3
    scale = 3600 * np.array([np.cos(np.deg2rad(origin[1])), 1.0])
    center, jac, profile, held, nstars, project = calibrate(
        image, WCS(h, naxis=2), mid.mjd, origin, scale
    )
    x, y = np.rint(center).astype(int)
    target = image[y + v, x + u].astype(float)
    target -= np.median(target)
    by, bx = np.mgrid[-14:15, -14:15].reshape(2, -1) * 35
    valid = (
        (np.hypot(by, bx) > 46)
        & (x + bx > 20)
        & (x + bx < image.shape[1] - 20)
        & (y + by > 20)
        & (y + by < image.shape[0] - 20)
    )
    cuts = image[y + by[valid, None] + v, x + bx[valid, None] + u].astype(float)
    cuts -= np.median(cuts, axis=1)[:, None]
    noise = scatter(cuts[np.isfinite(cuts)])
    cuts = cuts[np.max(abs(cuts), axis=1) < 10 * noise]
    n = len(cuts)

    def models(en):
        a, b = (en @ jac.T + center - [x, y]).T
        return map_coordinates(profile, [16 + v - b[:, None], 16 + u - a[:, None]])

    if translations is not None:
        # Use identical detector-pixel phases for target and comparison templates.
        # Correct each measured position for its subpixel box-center offset.
        locations = project(origin + translations / scale)
        shifts = np.rint(locations - center).astype(int)
        px, py = (shifts + [x, y]).T
        valid = (
            (px > 20)
            & (px < image.shape[1] - 20)
            & (py > 20)
            & (py < image.shape[0] - 20)
        )
        tx, ty = px[valid], py[valid]
        boxes = image[ty[:, None] + v, tx[:, None] + u].astype(float)
        boxes -= np.median(boxes, axis=1)[:, None]
        idx = np.flatnonzero(valid)[np.isfinite(boxes).all(1)]
        data = boxes[np.isfinite(boxes).all(1)]
        xy, *_ = peaks(models(offsets), data)
        outputs = np.full((len(translations), 3), np.nan)
        outputs[idx, :2] = (
            xy + (center + shifts[idx] - locations[idx]) @ np.linalg.inv(jac).T
        )
        outputs[idx, 2] = np.max(abs(data), axis=1) / noise
        return outputs

    rng = np.random.default_rng(entry["exp"])
    truth = rng.uniform(-1.7, 1.7, (n, 2))
    factor = 10 ** (0.4 * (primary["MAGZERO"] - 25))
    injected = cuts + flux * factor * models(truth)
    xy, heights, fixed, counts = peaks(
        models(offsets), np.vstack([target, cuts, injected])
    )
    snr = heights / scatter(fixed[1 : n + 1])
    error = xy[-n:] - truth
    recovered = np.linalg.norm(error, axis=1) < 0.4
    sigma_plate = np.quantile(abs(held), 0.68, axis=0)
    sigma = np.hypot(np.quantile(abs(error[recovered]), 0.68, axis=0), sigma_plate)
    reject = []
    if max(abs(xy[0])) >= 2.2:
        reject.append("boundary")
    if snr[0] < 4:
        reject.append("weak peak")
    if recovered.mean() < 2 / 3:
        reject.append("low recovery")
    return {
        "exp": entry["exp"],
        "utc": mid.isot,
        "stars": nstars,
        "withheld": len(held),
        "median_held_arcsec": np.median(np.linalg.norm(held, axis=1)),
        "max_abs_pixel_sigma": max(abs(target)) / noise,
        "fixed_window_offset_en_arcsec": xy[0].tolist(),
        "peak_radec_deg": (origin + xy[0] / scale).tolist(),
        "snr": snr[0],
        "peak_flux_zp25": counts[0] / factor,
        "controls": n,
        "stronger": int((snr[1 : n + 1] >= snr[0]).sum()),
        "recovered": int(recovered.sum()),
        "conditional_sigma_en_arcsec": sigma.tolist(),
        "reject": reject,
    }


def main(cache):
    output = {}
    for name, sample in json.loads((here / "inputs.json").read_text()).items():
        directions = sample["directions"]
        radec = np.array([r["radec"] for r in directions])
        origin = radec.mean(0)
        rows = [
            single(cache, entry, origin, sample["prior_flux_zp25"])
            for entry in sample["frames"]
        ]
        # Per-exposure comparison only after selecting every peak.
        times = Time([r["utc"] for r in directions]).mjd
        for row in rows:
            t = Time(row["utc"]).mjd
            expect = [np.interp(t, times, col) for col in radec.T]
            diff = (np.array(row["peak_radec_deg"]) - expect) * 3600
            diff[0] *= np.cos(np.deg2rad(origin[1]))
            row["offset_from_prediction_en_arcsec"] = diff.tolist()
            print(
                name,
                row["exp"],
                row["utc"],
                row["stars"],
                round(row["snr"], 2),
                round(row["recovered"] / row["controls"], 2),
                np.round(diff, 2),
                row["reject"],
                flush=True,
            )
        output[name] = {"box_center_deg": origin.tolist(), "results": rows}
    (here / "results.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
