"""Fit actual September 2021 distractors, then compare positions on other dates."""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, sys.argv[1])
import orbit as o

here = Path(__file__).resolve().parent
read = lambda name: json.loads((here / name).read_text())
archive = read("anchor.json")
epoch = archive["epoch"]
seed = np.array(archive["state"])
scales = o.scales
rows = o.rows[7:21]
test = o.rows[:3] + o.rows[21:]
locations = o.sites(o.DATA / "sites.txt")


def fit(case):
    train = rows.copy()
    for rec in case["nights"]:
        a, b = rec["centroid"]
        xy = np.array([a, b]) - np.array(case["shift"]) / [
            3600 * np.cos(np.deg2rad(b)),
            3600,
        ]
        train.append({"t": rec["time"], "station": "807", "radec": xy})
    t, obs, _, direction, basis = o.geometry(train + test, locations)
    model = o.integrator(epoch, t - epoch, obs, 1.0)

    def errors(p):
        return (
            np.einsum("nij,nj->ni", basis, model(seed + p * scales) - direction)
            * o.ARCSEC
        )

    def loss(p):
        return errors(p)[:16].ravel()

    def jac(p):
        return np.column_stack(
            [(loss(p + d) - loss(p - d)) / 4e-6 for d in np.eye(6) * 2e-6]
        )

    sol = least_squares(loss, np.zeros(6), jac=jac, method="lm", max_nfev=40)
    delta = np.linalg.norm(errors(sol.x), axis=-1)
    state = seed + sol.x * scales
    ratio = np.linalg.norm(state[3:]) / np.sqrt(2 * o.MU / np.linalg.norm(state[:3]))
    assert (
        sol.success
        and ratio < 1
        and np.max(delta[14:16]) <= 0.60
        and np.mean(delta[:14] ** 2) ** 0.5 <= 0.18
    )
    return {
        "step": case["step"],
        "subaru_rms": np.mean(delta[:14] ** 2) ** 0.5,
        "worst_september": delta[14:16].max(),
        "speed_over_escape": ratio,
        "misses_arcsec": dict(
            zip(
                ["2017", "2018", "2019", "2012_worst"], [*delta[16:19], max(delta[19:])]
            )
        ),
    }


results = [fit(c) for c in read("september.json")]
(here / "impostors.json").write_text(json.dumps(results, indent=2) + "\n")
