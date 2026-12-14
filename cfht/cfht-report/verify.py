"""Check Pan-STARRS plates against Gaia DR3 and fit free straight lines to the peaks."""

import sys, json, warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

warnings.simplefilter("ignore", FITSFixedWarning)
base = Path(sys.argv[1])
plates = json.load(open(sys.argv[2]))
rows = json.load(open("../cfht-centers/results.json"))
cat = np.genfromtxt("gaia.csv", delimiter=",", names=True)
dec = cat["dec"]
dt = (56126.5 - 57388.5) / 365.25
sky = np.column_stack(
    (
        cat["ra"] + dt * cat["pmra"] / 3.6e6 / np.cos(np.radians(dec)),
        dec + dt * cat["pmdec"] / 3.6e6,
    )
)


def check(r):
    name = r["file"]
    im, h = fits.getdata(base / name, 1, header=True)
    wcs = WCS(h)

    def project(s):
        ref = wcs.all_world2pix(s, 0)
        a, b = ((ref - plates[name]["center"]) / 1000).T
        return (
            ref
            + np.column_stack((a * 0 + 1, a, b, a * a, a * b, b * b))
            @ r["calibration"]["correction_px"]
        )

    target = r["radec_deg"]
    scale = 3600 * np.array([np.cos(np.radians(target[1])), 1])
    jac = (project(target + np.eye(2) / scale) - project([target])).T
    xy = project(sky)
    dist = np.linalg.norm((sky - target) * scale, axis=1)
    x, y = xy.T
    ok = (x > 50) & (x < 2060) & (y > 16) & (y < 4595) & (dist < 300)
    a, b = np.rint(xy[ok]).astype(int).T
    v, u = np.mgrid[-9:10, -9:10].reshape(2, -1)
    patch = im[b[:, None] + v, a[:, None] + u].astype(float)
    valid = (patch.min(1) > 0) & (patch.max(1) < 42000)
    p = patch - np.median(patch[:, u * u + v * v > 55], axis=1)[:, None]
    dx, dy = (xy[ok] - np.column_stack((a, b))).T
    for _ in range(10):
        weight = p * np.exp(-((u - dx[:, None]) ** 2 + (v - dy[:, None]) ** 2) / 10)
        dx, dy = (weight @ np.column_stack((u, v)) / weight.sum(1).clip(1)[:, None]).T
    offset = (np.column_stack((a + dx, b + dy)) - xy[ok]) @ np.linalg.inv(jac).T
    valid &= np.linalg.norm(offset, axis=1) < 0.6
    med = np.median(offset[valid], axis=0)
    sig = 1.4826 * np.median(abs(offset[valid] - med), axis=0)
    return dict(
        count=int(valid.sum()),
        available=len(a),
        median_en=med.tolist(),
        scatter_en=sig.tolist(),
    )


checks = {r["file"]: check(r) for r in rows}


def test(rows):
    t = (np.array([r["mjd"] for r in rows]) - rows[0]["mjd"]) * 24
    pos = np.array([r["radec_deg"] for r in rows])
    y = (pos - pos[0]) * [3600 * np.cos(np.deg2rad(pos[0, 1])), 3600]
    err = np.array([r["sigma_en_arcsec"] for r in rows])
    off = np.array([checks[r["file"]]["median_en"] for r in rows])

    def fit(z):
        slopes = []
        for a, b in zip(z.T, err.T):
            X = np.column_stack((np.ones(len(t)), t)) / b[:, None]
            slopes.append(np.linalg.lstsq(X, a / b, rcond=None)[0][1])
        return slopes

    return dict(motion_arcsec_hr=fit(y), gaia_corrected=fit(y - off))


good = [r for r in rows if not r["reject"]]
red = [r for r in good if r["band"] == "R"]
out = dict(stars=checks, all=test(good), red=test(red), red_early=test(red[:-1]))
Path("plate-check.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
for k, v in checks.items():
    print(k, v["count"], np.round(v["median_en"], 3), np.round(v["scatter_en"], 3))
print(out["all"], out["red"], out["red_early"])
