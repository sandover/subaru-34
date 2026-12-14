"""Rebuild the offline calibration inputs from verified local CFHT detectors."""
import hashlib
from pathlib import Path
import sys

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from measure import here, origin, read, star_data


def export(folder):
    arrays = {}
    hashes = read("downloads.json")
    forecast = read("forecast.json")
    for name, plate in read("plates.json").items():
        if not forecast[name]["midpoint"].startswith("2012-07-18"):
            continue
        path = folder / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != hashes[name]:
            raise ValueError(f"Unexpected detector hash for {name}")
        band = forecast[name]["filter"][0]
        im, header = fits.getdata(path, 1, header=True)
        wcs = WCS(header)
        ref, _, hold, _, measured, clean, *_ = star_data(im, wcs, band, plate)
        # Three projected sky points let the notebook recover the local scale and rotation.
        base = np.array(origin[band])
        scale = 3600 * np.array([np.cos(np.deg2rad(base[1])), 1])
        arrays[name + "_grid"] = wcs.all_world2pix(np.vstack([base, base + np.eye(2) / scale]), 0)
        arrays[name] = np.column_stack((ref, measured, hold, clean))
    np.savez_compressed(here / "stars.npz", **arrays)


if __name__ == "__main__":
    export(Path(sys.argv[1]))
