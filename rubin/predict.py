"""Use disjoint additional seasons to predict the same Rubin visits."""

import json, sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from astropy.time import Time

here = Path(__file__).resolve().parent
root = here.parent
sys.path.insert(0, str(root))
import orbit as o

visits = json.loads((here / "visits.json").read_text())
assert len(visits) == 9
t, obs, _, sky, basis = o.geometry(
    [
        dict(
            t=Time(r["utc"]).mjd,
            station="X05",
            radec=r["reference"],
        )
        for r in visits
    ],
    o.sites(root / "data/sites.txt"),
)
project = o.integrator(o.epoch, t - o.epoch, obs, 1.0)
state = np.array(
    json.loads((root / "results/orbit.json").read_text())["first_21"][
        "state_au_au_per_day"
    ]
)
p = (state - o.seed) / o.scales
sig = np.array([float(r["sigma_arcsec"] or 0.20) for r in o.records])
days = np.floor(o.t)
V = np.kron(np.diag(sig**2) + 0.15**2 * (days[:, None] == days), np.eye(2))


def rays(x):
    return project(o.seed + x * o.scales)


def offset(x):
    return o.ARCSEC * np.einsum("ijk,ik->ij", basis, rays(x) - sky)


out = [
    dict(utc=r["utc"], visit=r["visit_id"], band=r["band"], depth=r["fiveSigmaDepth"])
    for r in visits
]
for name, idx in [
    ("all21", np.arange(21)),
    ("Hawaii", np.arange(7, 25)),
    ("through2019", np.r_[0:3, 7:21]),
]:
    ids = (idx[:, None] * 2 + np.arange(2)).ravel()
    L = np.linalg.inv(np.linalg.cholesky(V[np.ix_(ids, ids)]))
    fit = least_squares(
        lambda x: L @ o.residual(x)[ids],
        p,
        jac=lambda x: L @ o.jac(x)[ids],
        method="lm",
        xtol=1e-11,
    )
    assert fit.success
    x = fit.x
    C = np.linalg.inv(fit.jac.T @ fit.jac)
    J = np.stack(
        [(offset(x + dx) - offset(x - dx)) / 4e-6 for dx in np.eye(6) * 2e-6], axis=-1
    )
    for row, v, d, j in zip(out, rays(x), offset(x), J):
        row[name] = dict(
            ra=float(np.degrees(np.arctan2(v[1], v[0])) % 360),
            dec=float(np.degrees(np.arcsin(v[2]))),
            offset=d.tolist(),
            cov=(j @ C @ j.T).tolist(),
        )
    print(
        name, offset(x)[0], np.sqrt(np.linalg.eigvalsh(J[0] @ C @ J[0].T)), flush=True
    )
Path("predictions.json").write_text(json.dumps(out, indent=2) + "\n")
