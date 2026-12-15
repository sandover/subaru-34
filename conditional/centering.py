"""Test whether recentering unrelated image peaks can reconstruct the 2016 pair."""

from pathlib import Path
import sys, json
from collections import defaultdict
import numpy as np
from astropy.time import Time
from scipy.optimize import least_squares

root = Path(sys.argv[1])
sys.path.insert(0, str(root))
import orbit as o

here = Path(__file__).resolve().parent
z = np.load(here / "wide.npz")
images = json.loads((root / "chain-test/inputs.json").read_text())
anchor = json.loads((root / "chain-test/anchor.json").read_text())
epoch = anchor["epoch"]
state = np.array(anchor["state"])
dates = z["dates"][1:]
rows = o.rows[7:21] + [
    dict(
        t=np.mean([Time(im["midpoint"]).mjd for im in images if im["date"] == d]),
        station="807",
        radec=[0.0, 0.0],
    )
    for d in dates
]
t, obs, _, sky, basis = o.geometry(rows, o.sites(o.DATA / "sites.txt"))
predict = o.integrator(epoch, t - epoch, obs, 1.0)
center = predict(state)
for i, ray in enumerate(center[14:]):
    rows[i + 14]["radec"] = [
        np.rad2deg(np.arctan2(ray[1], ray[0])) % 360,
        np.rad2deg(np.arcsin(ray[2])),
    ]
_, _, _, sky, basis = o.geometry(rows, o.sites(o.DATA / "sites.txt"))


def residual(x):
    return o.ARCSEC * np.einsum(
        "nij,nj->ni", basis, predict(state + x * o.scales) - sky
    )


def derivative(x):
    return np.stack(
        [(residual(x + d) - residual(x - d)) / 4e-6 for d in np.eye(6) * 2e-6], axis=2
    )


offset = residual(np.zeros(6))
J = derivative(np.zeros(6))
assert np.max(abs(offset[14:])) < 1e-5
f = z["scores"][1:].copy()
f[~np.isfinite(f).all(axis=2)] = -np.inf
n = len(z["centers"])
night = []
strengths = []
tweaks = []
for y in ["2017", "2018", "2019"]:
    mask = np.flatnonzero([d.startswith(y) for d in dates])
    cube = f[mask].transpose(1, 0, 2).reshape(n, -1)
    assert np.isfinite(cube.max(axis=1)).all()
    best = cube.argmax(axis=1)
    night.append(mask[best // 81] + 14)
    strengths.append(cube.max(axis=1))
    tweaks.append(np.c_[best % 81 // 9 - 4, best % 9 - 4] * 0.3)
night = np.array(night).T
strengths = np.array(strengths).T
tweaks = np.stack(tweaks, axis=1)
groups = defaultdict(list)
for i, idx in enumerate(night):
    groups[tuple(idx)].append(i)
errors = np.zeros((n, 2, 2))
cost = np.zeros(n)
for combo, subset in groups.items():
    idx = np.r_[0:12, list(combo)]
    V = np.kron(
        np.diag(np.r_[np.full(12, 0.2), np.full(3, 0.25)] ** 2)
        + 0.15**2 * np.equal.outer(np.floor(t[idx]), np.floor(t[idx])),
        np.eye(2),
    )
    W = np.linalg.inv(np.linalg.cholesky(V))
    L = W @ J[idx].reshape(-1, 6)
    Y = np.tile(offset[idx], (len(subset), 1, 1))
    Y[:, -3:] -= tweaks[subset]
    Y = W @ Y.reshape(len(subset), -1).T
    x = -np.linalg.pinv(L) @ Y
    cost[subset] = np.sum((Y + L @ x) ** 2, axis=0)
    errors[subset] = offset[12:14] + np.einsum("ijk,kl->lij", J[12:14], x)
    if 0 in subset:

        def err(p):
            a = residual(p)[idx]
            a[-3:] -= tweaks[0]
            return W @ a.ravel()

        fit = least_squares(
            err,
            x[:, 0],
            jac=lambda p: W @ derivative(p)[idx].reshape(-1, 6),
            method="lm",
            xtol=1e-10,
        )
        assert fit.success
        actual = residual(fit.x)[12:14]
        print("target nonlinear", actual, "linear", errors[0], flush=True)
        assert np.max(abs(actual - errors[0])) < 0.005
rms = np.sqrt((errors**2).sum(axis=2).mean(axis=1))
asbright = (strengths >= strengths[0]).all(axis=1)
out = dict(
    controls=n - 1,
    dates=dates[night[0] - 14].tolist(),
    adjustments=tweaks[0].tolist(),
    scores=strengths[0].tolist(),
    rms=float(rms[0]),
    nonlinear_rms=float(np.sqrt(np.mean(np.sum(actual**2, axis=1)))),
    as_good=int(sum(rms[1:] <= rms[0])),
    as_bright=int(sum(asbright[1:])),
    both=int(sum(asbright[1:] & (rms[1:] <= rms[0]))),
    below_original=int(sum(rms[1:] <= 0.09428723648594808)),
    median=float(np.median(rms[1:])),
)
print(out)
(here / "centering.json").write_text(json.dumps(out, indent=2) + "\n")
np.savez_compressed(
    here / "centering.npz",
    night=night,
    strengths=strengths,
    errors=errors,
    cost=cost,
    tweaks=tweaks,
)
