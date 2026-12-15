"""Check two DECam images at saved forecasts using a point-source filter."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time, TimeDelta
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, map_coordinates

HERE = Path(__file__).resolve().parent


def check_image(record, directory):
    source = directory / record["filename"]
    with source.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest != record["sha256"]:
        raise ValueError(f"Unexpected FITS hash for {source.name}")

    with fits.open(source) as (primary, detector):
        header = primary.header
        assert header["EXPNUM"] == record["exposure"]
        assert header["PROPID"] == record["proposal"]
        assert detector.name == record["detector"]
        assert detector.header["CCDNUM"] == record["ccd"]
        midpoint = Time(header["DATE-OBS"], scale="utc") + TimeDelta(
            header["EXPTIME"] / 2, format="sec"
        )
        assert abs((midpoint - Time(record["midpoint_utc"])).sec) < 0.001
        assert float(header["EXPTIME"]) == record["seconds"]
        wcs = WCS(detector.header, naxis=2)
        fwhm = detector.header["FWHM"]
        zero_point = header.get("MAGZERO")
        if zero_point is None and header.get("MAGZPT") is not None:
            zero_point = header["MAGZPT"] + 2.5 * np.log10(header["EXPTIME"])
        positions = {}
        for forecast in ("saved_joint_deg", "saved_without_2021_deg"):
            xy = wcs.all_world2pix([record[forecast]], 0)[0]
            edge = float(np.min(np.r_[xy, np.array(detector.data.shape[::-1]) - 1 - xy]))
            assert edge > 100
            x, y = np.rint(xy).astype(int)
            patch = detector.data[y - 100:y + 101, x - 100:x + 101].astype(float)
            center = xy - [x - 100, y - 100]
            assert patch.shape == (201, 201)
            positions[forecast] = {
                "edge_pixels": edge,
                **measure_patch(patch, center, fwhm / 2.355, zero_point),
            }
    return {
        "exposure": record["exposure"],
        "midpoint_utc": midpoint.isot,
        "detector": record["detector"],
        "fwhm_pixels": fwhm,
        "positions": positions,
    }


def measure_patch(patch, center, sigma, zero_point):
    assert np.isfinite(patch).all()
    patch -= np.median(patch)

    def filter_image(image):
        return gaussian_filter(image, sigma) - gaussian_filter(image, 4 * sigma)

    radius = int(np.ceil(sigma * 22))
    y, x = np.mgrid[-radius:radius + 1, -radius:radius + 1]
    profile = np.exp(-(x*x + y*y) / (2 * sigma**2))
    profile /= profile.sum()
    response = filter_image(patch) / filter_image(profile)[radius, radius]

    def sample(positions):
        return map_coordinates(response, np.asarray(positions)[..., ::-1].T, order=1)

    offsets = [(x, y) for x in range(-70, 71, 7) for y in range(-70, 71, 7)
               if 16 < np.hypot(x, y) < 73]
    controls = center + offsets
    noise_sample = sample(controls)
    baseline = np.median(noise_sample)
    scatter = 1.4826 * np.median(abs(noise_sample - baseline))
    assert scatter > 0
    search = np.array([(x, y) for x in np.arange(-5, 5.1, 0.5)
                       for y in np.arange(-5, 5.1, 0.5) if np.hypot(x, y) <= 5])
    values = sample(center + search)
    best = int(np.argmax(values))
    peaks = [sample(position + search).max() for position in controls]
    return {
        "forced_score": (sample([center])[0] - baseline) / scatter,
        "peak_score": (values[best] - baseline) / scatter,
        "peak_offset_pixels": search[best].tolist(),
        "control_count": len(controls),
        "control_peaks_as_high": int(np.count_nonzero(peaks >= values[best])),
        "header_model_5sigma_mag": (
            float(zero_point - 2.5 * np.log10(5 * scatter)) if zero_point is not None else None
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Directory containing both detector files")
    args = parser.parse_args()
    records = json.loads((HERE / "exposures.json").read_text())
    results = [check_image(record, args.directory) for record in records]
    print(json.dumps(results, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
