"""Forecast ellipses for the omitted 2017–19 dates and September 2016 pair."""

from pathlib import Path
import sys, json
import numpy as np

sys.path.insert(0, sys.argv[1])
import orbit as o

here = Path(__file__).resolve().parent
out = {}
for i in range(4):
    fit = json.loads((here / f"fit-{i}.json").read_text())
    ids = np.array(fit["training"])
    err = np.array(
        [float(o.records[j]["sigma_arcsec"] or 0.20) for j in range(len(o.records))]
    )
    V = np.kron(
        np.diag(err**2) + 0.15**2 * np.equal.outer(np.floor(o.t), np.floor(o.t)),
        np.eye(2),
    )
    idx = (ids[:, None] * 2 + np.arange(2)).ravel()
    state = np.array(fit["state"])
    predict = o.integrator(fit["epoch"], o.t - fit["epoch"], o.obs, 1.0)

    def res(s):
        return (o.ARCSEC * np.einsum("ijk,ik->ij", o.basis, predict(s) - o.sky)).ravel()

    J = np.stack(
        [(res(state + d) - res(state - d)) / 4e-6 for d in np.diag(o.scales * 2e-6)],
        axis=1,
    )
    residual = res(state)
    cov = np.linalg.inv(J[idx].T @ np.linalg.solve(V[np.ix_(idx, idx)], J[idx]))
    q = {}
    for j in ([i] if i < 3 else [21]) + [19, 20]:
        sl = slice(2 * j, 2 * j + 2)
        M = J[sl] @ cov @ J[sl].T
        delta = residual[sl]
        q[o.records[j]["id"]] = dict(
            offset=delta.tolist(),
            axes=np.sqrt(np.linalg.eigvalsh(M)).tolist(),
            radius=float(np.sqrt(delta @ np.linalg.solve(M + V[sl, sl], delta))),
        )
    out[i] = q
    print(i, next(iter(q.values())), flush=True)
(here / "precision.json").write_text(json.dumps(out, indent=2) + "\n")
