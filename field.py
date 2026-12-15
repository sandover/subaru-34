"""Sample the archived CFHT and DECam detectors on a common sky grid."""

import csv, json, sys, hashlib
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, gaussian_filter
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

files = list(csv.DictReader(open("data/images.csv")))
rows = {r["id"]: r for r in csv.DictReader(open("data/positions.csv"))}
res = json.load(open("results/orbit.json"))["first_21"][
    "predicted_minus_observed_east_north_arcsec"
]
# One detector per epoch. Use the r frames for 2017 and 2018.
indices = [0, 5, 8, 11, 16, 17]
fig, axes = plt.subplots(2, 3, figsize=(11, 7.8), facecolor="#f6f5ef")
fig.subplots_adjust(
    top=0.85, bottom=0.1, hspace=0.26, wspace=0.04, left=0.04, right=0.96
)
fig.text(
    0.06,
    0.94,
    "A moving source across nine years?",
    fontsize=24,
    weight="bold",
    color="#17354a",
)
fig.text(
    0.06,
    0.895,
    "CFHT / MegaCam and Blanco / DECam     •     8″ fields     •     North up, east left",
    fontsize=13,
)
caption = fig.text(
    0.06,
    0.036,
    "Cyan ring: orbit prediction     •     Gold ticks: measured center     •     2012 lies outside the fit     /     Brandon Harvey",
    fontsize=11,
)
samples = {}
checks = {}
y, x = np.mgrid[-250:251, -250:251] * 0.1
for ax, i in zip(axes.flat, indices):
    r = files[i]
    key = r["id"]
    u = r["detector_url"]
    name = (
        r["exposure"]
        if key == "C1"
        else u.split("/")[-2] + "-" + u.split("=")[-1].split(",")[-1] + ".fits.fz"
    )
    f = next(Path(p) / name for p in sys.argv[1:] if (Path(p) / name).is_file())
    checks[name] = hashlib.sha256(f.read_bytes()).hexdigest()
    a, b = [float(rows[key][k]) for k in ("ra_deg", "dec_deg")]
    with fits.open(f) as h:
        im = h[-1]
        band = (
            im.header.get("FILTER", h[0].header.get("FILTER")).split()[0].split(".")[0]
        )
        header = im.header.copy()
        if key == "C1":
            # MegaCam records the date and UTC start in separate keywords.
            from astropy.time import Time
            start = Time(header["DATE-OBS"] + "T" + header["UTC-OBS"], scale="utc")
            assert abs((start.mjd - header["MJD-OBS"]) * 86400) < 0.02
            header["DATE-OBS"] = start.isot
            if "RADECSYS" in header and "RADESYS" not in header:
                header.rename_keyword("RADECSYS","RADESYS")
        w = WCS(header).celestial
        xx, yy = w.all_world2pix(
            a - x / (3600 * np.cos(np.deg2rad(b))), b + y / 3600, 0
        )
        if key == "C1":
            # Apply the same reference-star correction as cfht/cfht-centers/measure.py.
            plate = json.load(open("cfht/plates.json"))[name]
            record = next(
                q
                for q in json.load(open("cfht/cfht-centers/results.json"))
                if q["file"] == name
            )
            px, py = (
                np.column_stack([xx.ravel(), yy.ravel()]) - plate["center"]
            ).T / 1000
            design = np.column_stack([np.ones_like(px), px, py, px**2, px * py, py**2])
            dx, dy = (design @ record["calibration"]["correction_px"]).T
            xx += dx.reshape(x.shape)
            yy += dy.reshape(y.shape)
        z = map_coordinates(im.data.astype(float), [yy, xx], order=1, cval=np.nan)
    z = gaussian_filter(z, 2.5)
    z -= np.nanmedian(z)
    z /= 1.4826 * np.nanmedian(abs(z))
    samples[key] = z.astype("f4")
    ax.imshow(
        z[210:291, 210:291],
        extent=(-4.05, 4.05, -4.05, 4.05),
        origin="lower",
        vmin=-2,
        vmax=5,
        cmap="gray",
    )
    ax.axis("off")
    ax.set_title(
        f"{rows[key]['utc'][:10]}   /   {band}   /   {key}", fontsize=12, weight="bold"
    )
caption.set_visible(False)
fig.savefig("figures/fields.png", dpi=150)
caption.set_visible(True)
for ax, key in zip(axes.flat, samples):
    e, n = res[key]
    ax.add_patch(Circle((-e, n), 0.95, fill=False, color="#49fff4", lw=1.3))
    for sign in [-1, 1]:
        ax.plot([sign * 0.42, sign * 0.78], [0, 0], color="#ffd65a", lw=2)
fig.savefig("figures/guide.png", dpi=150)
np.savez_compressed("data/fields.npz", **samples)
Path("data/detectors.json").write_text(json.dumps(checks, indent=2) + "\n")
