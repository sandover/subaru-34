"""Leave out a Chilean date both at initialization and during orbit fitting."""

from pathlib import Path
import sys, json
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, sys.argv[1])
import orbit as o

omit = int(sys.argv[2])
idx = np.array([i for i in [0, 1, 2, *range(7, 19)] if i != omit])
err = np.array([float(o.records[i]["sigma_arcsec"]) for i in idx])
V = np.kron(
    np.diag(err**2) + 0.15**2 * np.equal.outer(np.floor(o.t[idx]), np.floor(o.t[idx])),
    np.eye(2),
)
W = np.linalg.inv(np.linalg.cholesky(V))
sel = np.array([7, *idx[idx < 3][-2:]])
assert set(sel).issubset(idx)
epoch = o.t[7]
dt = o.t - epoch
a = np.concatenate([o.basis[sel], o.basis[sel] * dt[sel, None, None]], axis=2).reshape(
    6, 6
)
b = np.einsum("ijk,ik->ij", o.basis[sel], o.obs[sel]).ravel()
seed = np.linalg.solve(a, b)
print("seed", sel, seed, flush=True)
project = o.integrator(epoch, dt[idx], o.obs[idx], 1.0)


def residual(x):
    dif = project(seed + x * o.scales) - o.sky[idx]
    return W @ (o.ARCSEC * np.einsum("ijk,ik->ij", o.basis[idx], dif).ravel())


def jac(x):
    return np.stack(
        [(residual(x + d) - residual(x - d)) / 4e-6 for d in np.eye(6) * 2e-6], axis=1
    )


fit = least_squares(
    residual, np.zeros(6), jac=jac, method="lm", xtol=1e-10, max_nfev=25
)
assert fit.success
state = seed + fit.x * o.scales
assert np.linalg.norm(state[3:]) ** 2 < 2 * o.MU / np.linalg.norm(state[:3])
miss = (
    np.linalg.norm(o.integrator(epoch, dt, o.obs, 1.0)(state) - o.sky, axis=1)
    * o.ARCSEC
)
out = dict(
    omit=omit,
    init=sel.tolist(),
    training=idx.tolist(),
    epoch=epoch,
    state=state.tolist(),
    chi2=float(fit.fun @ fit.fun),
    miss=miss.tolist(),
)
print(omit, miss[:3], miss[19:21], out["chi2"], flush=True)
Path(__file__).with_name(f"fit-{omit}.json").write_text(
    json.dumps(out, indent=2) + "\n"
)
