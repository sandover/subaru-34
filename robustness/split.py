"""Fit two disjoint sets and stress each night's astrometric zero point."""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

here = Path(__file__).resolve().parent
public = here.parent
sys.path.insert(0, str(public))
import orbit as o

initial = json.loads((here.parent / "dynamics/initial.json").read_text())
assert initial["epoch"] == o.epoch
state = np.array(
    json.loads((public / "results/orbit.json").read_text())["first_21"][
        "state_au_au_per_day"
    ]
)
start = (state - o.seed) / o.scales
days = np.floor(o.t)
errors = np.array([float(r["sigma_arcsec"] or 0.20) for r in o.records])
V = np.kron(np.diag(errors**2) + 0.15**2 * (days[:, None] == days), np.eye(2))
J = o.jac(start)
mass = np.array([m for m, y in initial["planets"]])
planets = np.array([y for m, y in initial["planets"]])
b = np.deg2rad(84381.448 / 3600)
c, s = np.cos(b), np.sin(b)
rotate = np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def encounter(x):
    # Use the saved barycentric initial conditions and transform only the change.
    dy = ((x - start) * o.scales).reshape(2, 3) @ rotate
    body = initial["objects"]["central"] + dy.ravel()

    def derivative(t, y):
        z = y.reshape(-1, 6)
        delta = z[None, :5, :3] - z[:, None, :3]
        r = np.linalg.norm(delta, axis=2)
        np.fill_diagonal(r, np.inf)
        a = np.einsum("ij,ijk->ik", mass / r**3, delta) * o.MU
        return np.column_stack((z[:, 3:], a)).ravel()

    sol = solve_ivp(
        derivative,
        (0, 60 * 365.25),
        np.r_[planets.ravel(), body],
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
        dense_output=True,
    )
    assert sol.success

    def distance(t):
        z = sol.sol(t).reshape(-1, 6)
        return np.linalg.norm(z[-1, :3] - z[-2, :3])

    minimum = minimize_scalar(distance, bounds=(0, 60 * 365.25), method="bounded")
    assert minimum.success
    return dict(au=minimum.fun, year=2000 + (o.epoch + minimum.x - 51544.5) / 365.25)


def test(idx, stress=True):
    ids = (2 * idx[:, None] + np.arange(2)).ravel()
    W = np.linalg.inv(np.linalg.cholesky(V[np.ix_(ids, ids)]))

    def refit(bias, x, jac):
        # Reuse the local derivative for small corrections. Reintegrate each step.
        gain = np.linalg.pinv(W @ jac[ids]) @ W
        for _ in range(12):
            diff = o.residual(x)[ids] - bias
            step = gain @ diff
            if np.linalg.norm(W @ jac[ids] @ step) < 1e-5:
                return x, float(np.linalg.norm(W @ diff) ** 2)
            x = x - step
        raise RuntimeError("refit failed to converge")

    x, _ = refit(0, start, J)
    jac = o.jac(x)
    x, cost = refit(0, x, jac)
    result = dict(
        ids=[o.records[i]["id"] for i in idx],
        cost=cost,
        state_au_au_per_day=(o.seed + x * o.scales).tolist(),
        nominal=encounter(x),
    )
    if not stress:
        return result

    gain = np.linalg.pinv(W @ jac[ids]) @ W
    cov = gain @ V[np.ix_(ids, ids)] @ gain.T
    delta = o.residual(x).reshape(-1, 2)
    result["omitted"] = {}
    for i, row in enumerate(o.records):
        if i in idx:
            continue
        sl = slice(2 * i, 2 * i + 2)
        C = jac[sl] @ cov @ jac[sl].T + V[sl, sl]
        d = delta[i]
        result["omitted"][row["id"]] = dict(
            offset_arcsec=d.tolist(),
            separation_arcsec=np.linalg.norm(d),
            sigma=np.sqrt(d @ np.linalg.solve(C, d)),
            axes_arcsec=np.sqrt(np.linalg.eigvalsh(C)).tolist(),
        )

    # Differentiate the distance in orbit coordinates, then map to each night.
    h = 2e-6
    grad = np.array(
        [
            (encounter(x + e)["au"] - encounter(x - e)["au"]) / (2 * h)
            for e in np.eye(6) * h
        ]
    )
    dates = np.array([o.records[i]["utc"][:10] for i in idx])
    unique, which = np.unique(dates, return_inverse=True)
    night_gain = gain @ np.kron(np.eye(len(unique))[which], np.eye(2))
    slope = (grad @ night_gain).reshape(-1, 2)
    lengths = np.linalg.norm(slope, axis=1)
    bias = 0.30 * slope / lengths[:, None]
    result["increase_east_north_arcsec"] = dict(zip(unique, bias.tolist()))
    result["linear_change_au"] = 0.30 * lengths.sum()
    for label, sign in [("increase", 1), ("decrease", -1)]:
        q, score = refit(sign * bias[which].ravel(), x, jac)
        result[label] = dict(**encounter(q), cost=score)
    return result


A = np.r_[2, 7:25]
B = np.r_[0:2, 3:7]
assert np.array_equal(np.sort(np.r_[A, B]), np.arange(25))
out = {"control": encounter(start)}
for key, idx in [
    ("A", A),
    ("B", B),
    ("joint", np.arange(25)),
    ("A_without_CFHT", np.r_[2, 7:21]),
]:
    out[key] = test(idx, key != "joint")
    print(key, out[key]["cost"], out[key]["nominal"], flush=True)
out["extra_cost"] = out["joint"]["cost"] - out["A"]["cost"] - out["B"]["cost"]
(here / "results.json").write_text(json.dumps(out, indent=2) + "\n")
