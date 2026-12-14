"""Measure known asteroids on the July 18 CFHT detectors used for Subaru 34."""
import argparse
import csv
import json
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy.coordinates import Angle
from astropy.time import Time
from astropy.wcs import FITSFixedWarning
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares, root
from scipy.spatial import Delaunay

HERE = Path(__file__).resolve().parent
CAMERAS = HERE.parent
sys.path.insert(0, str(CAMERAS))
from plates import basis, fits, WCS  # noqa: E402

warnings.filterwarnings("ignore", category=FITSFixedWarning)
IDENTITY = CAMERAS / "identity"


def load(path):
    return json.loads(path.read_text())


def horizons(path):
    reply = load(path)
    answer = reply.get("answer", reply)
    table = answer["result"].split("$$SOE")[1].split("$$EOE")[0]
    positions = {}
    for row in csv.reader(table.strip().splitlines()):
        utc = Time.strptime(row[0].strip(), "%Y-%b-%d %H:%M:%S.%f", scale="utc")
        positions[utc.isot] = (float(row[3]), float(row[4]),
                               float(row[5]), float(row[6]), float(row[11]))
    return positions


def skybot(exposure):
    answer = load(IDENTITY / f"skybot-{exposure}.json")["answer"]
    for line in answer.splitlines():
        if line.startswith("#"):
            continue
        number, name, ra, dec, _, mag, error, *_ = map(str.strip, line.split("|"))
        if number != "-" and float(mag) < 22.6 and float(error) < 1:
            yield number, name, (
                Angle(ra, unit="hourangle").degree, Angle(dec, unit="deg").degree,
            )


def measure(image, predicted, seeing):
    x0, y0 = np.rint(predicted).astype(int)
    if not (57 < x0 < 2055 and 25 < y0 < 4587):
        return None

    y, x = np.mgrid[-22:23, -22:23]
    tile = image[y0 + y, x0 + x].astype(float)
    smooth = gaussian_filter(tile, seeing) - gaussian_filter(tile, seeing * 4)
    search = np.hypot(x + x0 - predicted[0], y + y0 - predicted[1]) < 14
    py, px = np.unravel_index(np.argmax(np.where(search, smooth, -np.inf)), tile.shape)
    py, px = y[py, px], x[py, px]
    fit = np.hypot(x - px, y - py) <= 9
    x, y, z = x[fit] - px, y[fit] - py, tile[fit]
    sky = np.median(z)
    scatter = 1.4826 * np.median(np.abs(z - sky))
    if scatter <= 0 or np.any(~np.isfinite(z)) or np.max(z) > 42000:
        return None

    def residual(params):
        amplitude, dx, dy, width, b0, bx, by = params
        profile = np.exp(-((x - dx)**2 + (y - dy)**2) / (2 * width**2))
        return (amplitude * profile + b0 + bx * x + by * y - z) / scatter

    answer = least_squares(
        residual, [max(0, np.max(z) - sky), 0, 0, seeing, sky, 0, 0],
        bounds=([0, -3, -3, 0.65 * seeing, -np.inf, -np.inf, -np.inf],
                [np.inf, 3, 3, 1.65 * seeing, np.inf, np.inf, np.inf]),
        loss="soft_l1",
    )
    amplitude, dx, dy, width, *_ = answer.x
    covariance = np.linalg.pinv(answer.jac.T @ answer.jac)
    return (
        np.array([x0 + px + dx, y0 + py + dy]),
        float(amplitude / np.sqrt(covariance[0, 0])),
        float(width),
    )


def run(folder, inspect):
    frames = [row for row in load(IDENTITY / "exposures.json")
              if row["utc"].startswith("2012-07-18")]
    plates = load(CAMERAS / "plates.json")
    seeing = load(CAMERAS / "comparison.json")["frames"]
    ephemerides = {"720422": horizons(IDENTITY / "horizons-720422.json")}
    for path in HERE.glob("horizons-*.json"):
        ephemerides[path.stem.split("-")[1]] = horizons(path)
    results = []
    for frame in frames:
        name, utc = frame["file"], frame["utc"]
        image, header = fits.getdata(folder / name, 1, header=True)
        midpoint = Time(header["MJD-OBS"], format="mjd", scale="utc")
        if abs((Time(utc, scale="utc") - midpoint).sec - header["EXPTIME"] / 2) > 0.001:
            raise ValueError(f"Saved midpoint disagrees with FITS header for {name}")
        wcs = WCS(header)
        plate = plates[name]
        origin = np.array(plate["center"])
        correction = np.array(plate["correction"])
        stars = np.array(plate["star_xy"])
        hull = Delaunay(stars)

        def corrected(raw):
            return raw + basis(raw - origin) @ correction

        for number, asteroid, skybot_sky in skybot(name[:7]):
            ref = ephemerides.get(number, {}).get(utc)
            if ref is None and not inspect:
                continue
            sky = ref[:2] if ref else skybot_sky
            predicted = corrected(wcs.all_world2pix([sky], 0)[0])
            sigma = seeing[name]["sigma"]
            measurement = measure(image, predicted, sigma)
            if measurement is None:
                continue
            measured, snr, width = measurement
            raw = root(lambda xy: corrected(xy) - measured, measured)
            if not raw.success:
                raise RuntimeError(f"Plate inversion failed for {name}, {asteroid}")
            ra, dec = wcs.all_pix2world([raw.x], 0)[0]
            east = (ra - sky[0]) * 3600 * np.cos(np.deg2rad(sky[1]))
            north = (dec - sky[1]) * 3600
            candidate_distance = ""
            if frame["measured"]:
                candidate_ra, candidate_dec = frame["position_deg"]
                candidate_distance = 3600 * np.hypot(
                    (ra - candidate_ra) * np.cos(np.deg2rad(candidate_dec)),
                    dec - candidate_dec,
                )
            results.append(dict(
                frame=name, utc=utc, number=number, asteroid=asteroid,
                source="Horizons" if ref else "SkyBoT", x_pred=predicted[0],
                y_pred=predicted[1], x_measured=measured[0], y_measured=measured[1],
                ra_pred=sky[0], dec_pred=sky[1], ra_deg=ra, dec_deg=dec,
                east_arcsec=east, north_arcsec=north, offset_arcsec=np.hypot(east, north),
                rate_east_horizons_arcsec_h=ref[2] if ref else "",
                rate_north_horizons_arcsec_h=ref[3] if ref else "",
                amplitude_snr=snr, sigma_pixels=width, star_sigma_pixels=sigma,
                within_plate_star_hull=hull.find_simplex(measured) >= 0,
                nearest_plate_star_pixels=np.linalg.norm(stars - measured, axis=1).min(),
                horizons_smaa3_arcsec=ref[4] if ref else "",
                distance_from_candidate_arcsec=candidate_distance,
            ))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fits_dir", type=Path)
    parser.add_argument("--inspect", action="store_true", help="Include SkyBoT-only trials.")
    args = parser.parse_args()
    rows = run(args.fits_dir, args.inspect)
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)
