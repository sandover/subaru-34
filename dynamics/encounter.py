"""Independent adaptive-step integration and Neptune mass control."""

import json
from pathlib import Path

import numpy as np
import rebound

data = json.loads(Path("initial.json").read_text())


def run(factor):
    sim = rebound.Simulation()
    sim.G = data["mu"]
    sim.integrator = "ias15"
    for i, (m, y) in enumerate(
        data["planets"] + [[0, y] for y in data["objects"].values()]
    ):
        sim.add(
            m=m * (factor if i == 4 else 1),
            x=y[0],
            y=y[1],
            z=y[2],
            vx=y[3],
            vy=y[4],
            vz=y[5],
        )
    sim.N_active = 5
    com = sim.com(last=5)

    def axes():
        return np.array([p.orbit(primary=com).a for p in sim.particles[5:]])

    sim.move_to_com()
    com = sim.com(last=5)
    start = axes()
    days = np.arange(0, 36526, 20)
    dist = []
    trace = []
    for t in days:
        sim.integrate(float(t))
        ps = sim.particles
        dist.append(
            np.linalg.norm([np.subtract(p.xyz, ps[4].xyz) for p in ps[5:]], axis=1)
        )
        if t % 360 == 0:
            trace.append(
                [
                    2018.71 + t / 365.25,
                    float(dist[-1][0]),
                    float((ps[5].orbit(primary=sim.com(last=5))).a),
                ]
            )
    com = sim.com(last=5)
    end = axes()
    out = {}
    for name, a, b, k, ds in zip(
        data["objects"], start, end, np.argmin(dist, axis=0), np.min(dist, axis=0)
    ):
        out[name] = dict(
            a0=a,
            a100=b,
            change=b - a,
            closest_year=2018.71 + days[k] / 365.25,
            closest_au=ds,
        )
    np.savetxt(
        "path-%d.csv" % factor,
        trace,
        delimiter=",",
        header="year,neptune_separation_au,barycentric_semimajor_axis_au",
        comments="",
        fmt="%.6f",
    )
    return out


result = {"normal": run(1), "massless_neptune": run(0)}
Path("encounter.json").write_text(json.dumps(result, indent=2) + "\n")
for k, v in result.items():
    print(k, v["central"])
    for col in v["central"]:
        print(col, np.percentile([r[col] for r in v.values()], [0, 50, 100]))
