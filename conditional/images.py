"""Compare the historical forecast and rigidly displaced trails in the same frames."""

from pathlib import Path
import json, sys
import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

wide = "--wide" in sys.argv
root = Path(sys.argv[1])
sys.path[:0] = [str(root / "chain-test"), str(root)]
import orbit as o
import replay as r

here = Path(__file__).resolve().parent
archive = json.loads((r.here / "anchor.json").read_text())
images = json.loads((r.here / "inputs.json").read_text())
folders = list(map(Path, sys.argv[2:]))
anchors = o.rows[7:21] + archive["positions"]
rows = [
    dict(
        t=Time(im["midpoint"]).mjd,
        station="568" if im["date"].startswith("2012") else "807",
        radec=im["sky"][0],
    )
    for im in images
]
t, obs, _, sky, axes = o.geometry(anchors + rows, o.sites(o.DATA / "sites.txt"))
state = np.array(archive["state"])
predict = o.integrator(archive["epoch"], t - archive["epoch"], obs, 1.0)
xyz = predict(state)


def residual(s):
    return o.ARCSEC * np.einsum("nij,nj->ni", axes, predict(s) - sky)


J = np.stack(
    [
        (residual(state + d) - residual(state - d)) / 4e-6
        for d in np.diag(o.scales * 2e-6)
    ],
    axis=2,
)
gain = np.linalg.pinv(J[:18].reshape(-1, 6))
V = np.diag(np.repeat([0.2] * 14 + [0.35] * 4, 2) ** 2) + 0.15**2 * np.kron(
    np.equal.outer(np.floor(t[:18]), np.floor(t[:18])), np.eye(2)
)
rng = np.random.default_rng(341217)
draws = rng.multivariate_normal(np.zeros(6), gain @ V @ gain.T, 2048)
dates = sorted(set(im["date"] for im in images))
slopes = np.array(
    [J[18:][[im["date"] == d for im in images]].mean(axis=0) for d in dates]
)
shifts = np.rint(np.einsum("nij,kj->kni", slopes, draws) / 0.3).astype(int)
shifts = shifts[(abs(shifts) <= 4).all(axis=(1, 2))]
paths = np.unique(
    np.vstack(
        [np.full(len(dates), 40), (shifts[:, :, 0] + 4) * 9 + shifts[:, :, 1] + 4]
    ),
    axis=0,
)
print("paths", paths.shape, flush=True)
data = r.defaultdict(list)
centers = np.array(
    [(0, 0)]
    + [
        (x, y)
        for x in range(-240, 241, 3)
        for y in range(-240, 241, 3)
        if 12 <= np.hypot(x, y) <= 240
    ]
)
if wide:
    centers = np.array(
        [(0, 0)]
        + [
            (x, y)
            for x in range(-180, 181, 6)
            for y in range(-180, 181, 6)
            if 12 <= np.hypot(x, y) <= 180
        ]
    )
for im, (x, y, z) in zip(images, xyz[18:]):
    im["sky"] = [[np.degrees(np.arctan2(y, x)) % 360, np.degrees(np.arcsin(z))]]
    data[im["date"]].append(im)
    # Reject off-chip centers cheaply. Keep a margin for the polynomial correction.
    if "coef" in im or (wide and im["date"][:4] != "2019"):
        continue
    file = next(d / im["file"] for d in folders if (d / im["file"]).exists())
    h = fits.getheader(file, 1)
    w = WCS(h, naxis=2)
    a = im["sky"][0]
    pos = w.all_world2pix(
        a + centers / (3600 * np.array([np.cos(np.deg2rad(a[1])), 1])), 0, quiet=True
    )
    centers = centers[((pos > 0) & (pos < [h["NAXIS1"], h["NAXIS2"]])).all(axis=1)]
print("centers", len(centers), flush=True)
r.centers = centers
r.offsets = centers[:, None, :] + r.fine
r.strengths = (0,)
scores = []
for d in dates:
    print(d, flush=True)
    scores.append(next(r.maps(data[d], folders))[0])
scores = np.array(scores)
ok = np.isfinite(scores).all(axis=(0, 2))
if wide:
    good = np.isfinite(scores).all(axis=2)
    ok = np.logical_and.reduce(
        [
            good[[d.startswith(year) for d in dates]].any(axis=0)
            for year in ("2012", "2017", "2018", "2019")
        ]
    )
assert ok[0]
print("valid controls", ok.sum() - 1, flush=True)
np.savez_compressed(
    here / ("wide.npz" if wide else "maps.npz"),
    scores=scores[:, ok],
    centers=centers[ok],
    paths=paths,
    dates=dates,
)
