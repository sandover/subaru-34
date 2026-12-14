"""Initialize the catalog at a common epoch as in dynamics/frequency.py."""

import gzip
import json
import sys
from pathlib import Path

import numpy as np
import rebound
from jplephem.spk import SPK

j = Path("../population/jpl-sbdb-tno.json.gz")
raw = gzip.decompress(j.read_bytes())
d = json.loads(raw)
catalog = [dict(zip(d["fields"], r)) for r in d["data"]]
epoch = 2461200.5
D = json.loads(Path("../dynamics/initial.json").read_text())
kernel = SPK.open(sys.argv[1])
sim = rebound.Simulation()
sim.G = D["mu"] * 365.25**2


def add(m, y):
    sim.add(
        m=m,
        x=y[0],
        y=y[1],
        z=y[2],
        vx=y[3] * 365.25,
        vy=y[4] * 365.25,
        vz=y[5] * 365.25,
    )


for m, y in D["planets"]:
    add(m, y)
add(0, D["objects"]["central"])
sim.N_active = 5
sim.integrator = "ias15"
sim.integrate((epoch - D["epoch"] - 2400000.5) / 365.25)
b = np.deg2rad(84381.448 / 3600)
c, s = np.cos(b), np.sin(b)
selected = []
sim.integrator = "whfast"
sim.dt = 0.1
for start in sorted({float(r["epoch"]) for r in catalog}):
    sun = kernel[0, 10].compute_and_differentiate(start)
    y = (
        np.array(sun) @ np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    ).flatten() / 149597870.7
    primary = rebound.Particle(
        m=1,
        x=y[0],
        y=y[1],
        z=y[2],
        vx=y[3] * 365.25,
        vy=y[4] * 365.25,
        vz=y[5] * 365.25,
    )
    group = rebound.Simulation()
    group.G = sim.G
    for p in sim.particles[:5]:
        group.add(p)
    group.integrator = "whfast"
    group.dt = 0.1
    if start != epoch:
        group.integrate((start - epoch) / 365.25)
    group.N_active = 5
    for row in catalog:
        if float(row["epoch"]) != start or row["ma"] is None:
            continue
        assert row["equinox"] == "J2000" and float(row["e"]) < 1
        i, node, w, M = np.radians([float(row[f]) for f in ["i", "om", "w", "ma"]])
        group.add(
            primary=primary,
            a=float(row["a"]),
            e=float(row["e"]),
            inc=i,
            Omega=node,
            omega=w,
            M=M,
        )
        selected.append(row)
    if start != epoch:
        group.integrate(0.0)
    for obj in group.particles[5:]:
        sim.add(obj)
assert len(selected) == len(catalog) - 1
if __name__ == "__main__":
    import csv

    # Full calendar years 2027–2126, all approaches within 4 au, flag boundaries.
    first = sim.t + (2461406.5 - epoch) / 365.25
    coords = np.empty((sim.N, 3))

    def distances(t):
        sim.integrate(t)
        sim.serialize_particle_data(xyz=coords)
        return np.linalg.norm(coords[5:] - coords[4], axis=1)

    d = np.array([distances(first + k * 0.1) for k in range(1001)])
    catalog = [
        {
            "pdes": "Subaru 34",
            "data_arc": "",
            "n_obs_used": 21,
            "sigma_a": None,
            "a": 58.69,
        }
    ] + selected
    with open("approaches.csv", "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("name,year,au,arc_days,observations,quality,interior".split(","))
        for i in np.argsort(d.min(axis=0)):
            k = d[:, i].argmin()
            if d[k, i] > 4:
                break
            r = catalog[i]
            quality = (
                float(r["data_arc"] or 0) >= 730
                and float(r["sigma_a"] or 1e10) / float(r["a"]) < 0.01
            )
            w.writerow(
                [
                    r["pdes"],
                    round(2027 + k / 10, 1),
                    round(d[k, i], 5),
                    r["data_arc"],
                    r["n_obs_used"],
                    quality,
                    0 < k < 1000,
                ]
            )
