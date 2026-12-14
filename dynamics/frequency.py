"""Screen all catalog orbits for Neptune approaches on a matched interval."""

import gzip
import json
import sys
from hashlib import sha256
from pathlib import Path

import numpy as np
import rebound
from jplephem.spk import SPK

j = Path("../population/jpl-sbdb-tno.json.gz")
raw = gzip.decompress(j.read_bytes())
d = json.loads(raw)
catalog = [dict(zip(d["fields"], r)) for r in d["data"]]
epoch = 2461200.5
D = json.loads(Path("initial.json").read_text())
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
control = rebound.Simulation()
control.G = sim.G
for particle in sim.particles[:5]:
    control.add(particle)
index = next(i for i, r in enumerate(selected) if r["pdes"] == "2000 SR331")
control.add(sim.particles[index + 6])
control.N_active = 5
control.integrator = "whfast"
control.dt = 0.5
phase = []
for year in range(0, 2000001, 100):
    control.integrate(year)
    center = control.com(last=5)
    body = control.particles[5].orbit(primary=center)
    nep = control.particles[4].orbit(primary=center)
    phase.append(5 * body.l - 2 * nep.l - 3 * body.pomega)
print("5:2 control span", np.degrees(np.ptp(np.unwrap(phase))))
t = sim.t
coords = np.empty((sim.N, 3))
earlier = sim.copy()
early = []
for k in range(1, 11):
    earlier.integrate(t - k * 0.1)
    earlier.serialize_particle_data(xyz=coords)
    early.append(np.linalg.norm(coords[5:] - coords[4], axis=1))
dist = []
for k in range(1001):
    sim.integrate(t + k * 0.1)
    sim.serialize_particle_data(xyz=coords)
    dist.append(np.linalg.norm(coords[5:] - coords[4], axis=1))
closest = np.min(dist[:301], axis=0)
for a in np.argsort(closest[1:])[:5]:
    print(
        selected[a]["full_name"],
        closest[a + 1],
        selected[a]["q"],
        selected[a]["data_arc"],
    )


def report(mask, threshold=closest[0]):
    ix = np.flatnonzero(mask)
    near = ix[closest[ix + 1] <= threshold]
    return dict(
        denominator=len(ix),
        as_close=len(near),
        objects=[
            dict(
                name=selected[i]["full_name"].strip(),
                au=closest[i + 1],
                arc=selected[i]["data_arc"],
            )
            for i in near
        ],
    )


out = dict(
    sha256=sha256(raw).hexdigest(),
    epoch=epoch,
    years=30,
    candidate_au=closest[0],
    within3=report(np.ones(len(selected), bool), 3.0),
    all=report(np.ones(len(selected), bool)),
    better=report(
        [
            float(r["data_arc"] or 0) >= 365 * 2
            and float(r["sigma_a"] or 1e10) / float(r["a"]) < 0.01
            for r in selected
        ]
    ),
)
print(len(selected), closest[0], len(out["all"]["objects"]), out["better"])
out["control_5_2_span_deg"] = np.degrees(np.ptp(np.unwrap(phase)))
out["sensitivity"] = {}
for years in [10, 25, 30, 40, 50, 100]:
    x = np.min(dist[: years * 10 + 1], axis=0)
    out["sensitivity"][years] = dict(
        candidate=x[0],
        closer=int(sum(x[1:] < x[0])),
        nearest=selected[np.argmin(x[1:])]["full_name"].strip(),
        minimum=min(x[1:]),
    )
x = np.min(early + dist[:291], axis=0)
out["one_year_earlier"] = dict(
    candidate=x[0],
    closer=int(sum(x[1:] < x[0])),
    nearest=selected[np.argmin(x[1:])]["full_name"].strip(),
    minimum=min(x[1:]),
)
Path("frequency.json").write_text(json.dumps(out, indent=2) + "\n")
