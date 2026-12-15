"""Test whether the July positions plus 2017–19 put the 2016 source in the right place."""

import sys, json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, sys.argv[1])
import orbit as o

ids = np.r_[0:3, 7:19]
assert all("H489648" not in o.records[i]["id"] for i in ids)
errors = np.array([float(o.records[i]["sigma_arcsec"]) for i in ids])
V = np.kron(
    np.diag(errors**2)
    + 0.15**2 * np.equal.outer(np.floor(o.t[ids]), np.floor(o.t[ids])),
    np.eye(2),
)
W = np.linalg.inv(np.linalg.cholesky(V))
idx = (2 * ids[:, None] + np.arange(2)).ravel()
fit = least_squares(
    lambda x: W @ o.residual(x)[idx],
    np.zeros(6),
    jac=lambda x: W @ o.jac(x)[idx],
    method="lm",
    xtol=1e-10,
)
assert fit.success
state = o.seed + fit.x * o.scales
err = np.linalg.norm(o.residual(fit.x).reshape(-1, 2), axis=1)
short = json.load(Path(__file__).with_name("shortlist.json").open())
rows = [
    dict(t=t, station=item["station"], radec=[ra, dec])
    for item in short
    for t, ra, dec in item["observations"]
]
t, obs, _, sky, basis = o.geometry(rows, o.sites(o.DATA / "sites.txt"))
pred = o.integrator(o.epoch, t - o.epoch, obs, 1.0)
dist = np.linalg.norm(pred(state) - sky, axis=1) * o.ARCSEC
parts = np.split(dist, np.cumsum([len(item["observations"]) for item in short])[:-1])
scores = sorted(
    [
        dict(
            id=item["id"],
            mjd=item["t"],
            rms=float(np.sqrt(np.mean(d * d))),
            errors=d.tolist(),
        )
        for item, d in zip(short, parts)
    ],
    key=lambda x: x["rms"],
)
assert np.allclose(err[19:21], scores[0]["errors"], atol=0.002)
jac = o.jac(fit.x)
cov = np.linalg.inv(fit.jac.T @ fit.jac)
forecast = jac[38:42] @ cov @ jac[38:42].T
res = dict(
    training=[o.records[i]["id"] for i in ids],
    training_rms=float(np.sqrt(np.mean(err[ids] ** 2))),
    state=state.tolist(),
    miss=dict(zip([r["id"] for r in o.records], err.tolist())),
    ranked=scores,
    forecast_sigma=np.sqrt(np.diag(forecast)).tolist(),
)
Path(__file__).with_name("holdout.json").write_text(json.dumps(res, indent=2) + "\n")
print(scores[:2], err, flush=True)
