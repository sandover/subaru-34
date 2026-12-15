"""Average matched image scores over the omitted-date orbit uncertainty."""

import json, sys
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from astropy.time import Time

here = Path(__file__).resolve().parent
root = Path(sys.argv[1])
sys.path[:0] = [str(root / "chain-test"), str(root)]
import orbit as o
import replay as r

images = json.loads((r.here / "inputs.json").read_text())
folders = list(map(Path, sys.argv[2:]))
wide = np.load(here / "wide.npz")
r.centers = wide["centers"]
r.strengths = (0,)
scores = []
angles = np.arange(16) * np.pi / 8
rad = np.sqrt(-2 * np.log(1 - (np.arange(10) + 0.5) / 10))
unit = (
    np.stack([np.cos(angles), np.sin(angles)], axis=1)[None, :, :] * rad[:, None, None]
).reshape(-1, 2)
sample = np.insert(unit, 40, [0.0, 0.0], axis=0)
for i, date in enumerate(["2017-11-15", "2018-09-17", "2019-09-04", "2012-07-18"]):
    fit = json.loads((here / f"fit-{i}.json").read_text())
    state = np.array(fit["state"])
    ids = np.array(fit["training"])
    err = np.array([float(o.records[j]["sigma_arcsec"]) for j in ids])
    V = np.kron(
        np.diag(err**2)
        + 0.15**2 * np.equal.outer(np.floor(o.t[ids]), np.floor(o.t[ids])),
        np.eye(2),
    )
    frames = [im for im in images if im["date"] == date]
    rows = [o.rows[j] for j in ids] + [
        dict(
            t=Time(im["midpoint"]).mjd,
            station="568" if i == 3 else "807",
            radec=im["sky"][0],
        )
        for im in frames
    ]
    t, obs, _, sky, basis = o.geometry(rows, o.sites(o.DATA / "sites.txt"))
    forecast = o.integrator(fit["epoch"], t - fit["epoch"], obs, 1.0)
    xyz = forecast(state)
    for im, (x, y, z) in zip(frames, xyz[len(ids) :]):
        im["sky"] = [[np.rad2deg(np.arctan2(y, x)) % 360, np.rad2deg(np.arcsin(z))]]
    J = np.stack(
        [
            o.ARCSEC
            * np.einsum("ijk,ik->ij", basis, forecast(state + d) - forecast(state - d))
            / 4e-6
            for d in np.diag(o.scales * 2e-6)
        ],
        axis=2,
    )
    M = J[: len(ids)].reshape(-1, 6)
    cov = np.linalg.inv(M.T @ np.linalg.solve(V, M))
    A = J[len(ids) :].mean(axis=0)
    ellipse = A @ cov @ A.T + 0.15**2 * np.eye(2)
    val, vec = np.linalg.eigh(ellipse)
    print(date, np.sqrt(val), flush=True)
    r.fine = (sample * np.sqrt(val)) @ vec.T
    r.offsets = r.centers[:, None, :] + r.fine
    scores.append(next(r.maps(frames, folders))[0])
scores = np.array(scores)[[3, 0, 1, 2]]
ok = np.isfinite(scores).all(axis=(0, 2))
assert ok[0]
actual = scores[:, ok]
np.savez_compressed(here / "ellipse-maps.npz", scores=actual, centers=r.centers[ok])
out = {}
for name, a in [
    ("exact", actual[:, :, 40]),
    ("mean", np.delete(actual, 40, axis=2).mean(axis=2)),
]:
    ranks = rankdata(-a, axis=1, method="max")
    costs = ranks.max(axis=0)
    out[name] = dict(
        controls=int(ok.sum() - 1),
        scores=a[:, 0].tolist(),
        ranks=ranks[:, 0].tolist(),
        matches=int(sum(costs[1:] <= costs[0])),
    )
print(out)
(here / "ellipse.json").write_text(json.dumps(out, indent=2) + "\n")
