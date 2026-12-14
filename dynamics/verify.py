"""Check the encounter with JPL positions and direct barycentric accelerations."""

import json
import sys
from pathlib import Path

import numpy as np
from jplephem.spk import SPK
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

d = json.loads(Path("initial.json").read_text())
ep = d["epoch"] + 2400000.5
kernel = SPK.open(sys.argv[1])
au = 149597870.7
days = np.arange(0, 36531, 2)
masses = (
    np.array(
        [
            132712440041.279419,
            22031.868551,
            324858.592,
            398600.435507 + 4902.800118,
            42828.375816,
            126712764.10,
            37940584.8418,
            5794556.4,
            6836527.10058,
        ]
    )
    * 86400**2
    / au**3
)
pos = CubicSpline(
    days,
    np.stack(
        [kernel[0, i].compute(ep + days).T / au for i in [10, *range(1, 9)]], axis=1
    ),
)
b = np.deg2rad(84381.448 / 3600)
c, s = np.cos(b), np.sin(b)
y = (
    np.array(d["objects"]["central"]).reshape(2, 3)
    @ np.array([[1, 0, 0], [0, c, s], [0, -s, c]])
).flatten()


def derivative(t, y):
    delta = pos(t) - y[:3]
    return np.r_[y[3:], (masses / np.linalg.norm(delta, axis=1) ** 3) @ delta]


sol = solve_ivp(
    derivative,
    [0, 36525],
    y,
    method="DOP853",
    rtol=1e-12,
    atol=1e-14,
    dense_output=True,
    max_step=30,
)
assert sol.success


def distance(t):
    return np.linalg.norm(sol.sol(t)[:3] - pos(t)[-1])


closest = minimize_scalar(distance, bounds=(0, 36525), method="bounded")


def a(t):
    z = sol.sol(t)
    return 1 / (2 / np.linalg.norm(z[:3]) - z[3:] @ z[3:] / masses.sum())


result = dict(
    jd_tdb=ep + closest.x,
    distance_au=closest.fun,
    start_au=a(0),
    end_au=a(36525),
    delta_au=a(36525) - a(0),
)
print(result)
Path("verification.json").write_text(json.dumps(result, indent=2) + "\n")
