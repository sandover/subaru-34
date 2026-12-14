"""Build massless test particles conditional on the proposed identifications."""

import json
import sys
from pathlib import Path

import numpy as np
from jplephem.spk import SPK

public = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(public))
import orbit as o

fit = json.loads((public / "results/orbit.json").read_text())
state = np.array(fit["first_21"]["state_au_au_per_day"])
p = (state - o.seed) / o.scales
A = o.jac(p).reshape(-1, 2, 6) / o.scales
sig = np.array([float(r["sigma_arcsec"] or 0.20) for r in o.records])
days = np.floor(o.t)
V = np.kron(np.diag(sig**2) + 0.15**2 * (days[:, None] == days), np.eye(2))
r = o.residual(p)
rng = np.random.default_rng(34042)
states = {"central": state}
for label, idx in [
    ("main", np.arange(21)),
    ("noNov", np.arange(19)),
    ("CFHT", np.arange(25)),
    ("no2021", np.r_[0:3, 7:21]),
]:
    ids = (idx[:, None] * 2 + np.arange(2)).ravel()
    M = A[idx].reshape(-1, 6)
    W = np.linalg.inv(V[np.ix_(ids, ids)])
    C = np.linalg.inv(M.T @ W @ M)
    center = state - C @ M.T @ W @ r[ids]
    states[label] = center
    if label == "main":
        for k, d in enumerate(rng.normal(size=(12, 6)) @ np.linalg.cholesky(C).T):
            states[f"draw{k}"] = center + d
    print(label, np.sqrt(np.mean(o.residual((center - o.seed) / o.scales)[ids] ** 2)))
kernel = SPK.open(sys.argv[1])


def pv(i):
    return (
        np.concatenate(kernel[0, i].compute_and_differentiate(o.epoch + 2400000.5))
        / 149597870.7
    )


def rotate(y):
    b = np.deg2rad(84381.448 / 3600)
    c, s = np.cos(b), np.sin(b)
    return (
        (y.reshape(2, 3) @ np.array([[1, 0, 0], [0, c, -s], [0, s, c]]))
        .flatten()
        .tolist()
    )


mass = np.r_[1.0, o.masses / o.MU]
inner = np.r_[1.0, mass[1:3], mass[3] + mass[4], mass[5]]
sun = np.average([pv(i) for i in [10, 1, 2, 3, 4]], axis=0, weights=inner)
planets = [(sum(inner), rotate(sun))] + [
    (mass[i + 1], rotate(pv(i))) for i in range(5, 9)
]
out = dict(
    mu=o.MU,
    epoch=o.epoch,
    planets=planets,
    objects={k: rotate(y + pv(10)) for k, y in states.items()},
)
Path("initial.json").write_text(json.dumps(out, indent=2) + "\n")
