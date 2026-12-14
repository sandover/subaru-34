"""WHFast integration. Arguments: signed years/step, duration in years, output npz."""

import json
import sys
from pathlib import Path

import numpy as np
import rebound

step = float(sys.argv[1])
duration = int(sys.argv[2])
data = json.loads(Path("initial.json").read_text())
sim = rebound.Simulation()
sim.G = data["mu"] * 365.25**2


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


for m, y in data["planets"]:
    add(m, y)
for y in data["objects"].values():
    add(0, y)
sim.N_active = 5
sim.move_to_com()
sim.integrator = "whfast"
sim.dt = step
sim.ri_whfast.safe_mode = 0
E = sim.energy()
out = []
times = []
for target in np.arange(0, duration + 1, 100) * np.sign(step):
    # Output on exact multiples of the step.
    sim.integrate(float(target), exact_finish_time=0)
    sim.synchronize()
    com = sim.com(last=5)
    ps = sim.particles
    neptune = ps[4].orbit(primary=com)
    # Use total planetary system mass for all barycentric test particles.
    orbits = [p.orbit(primary=com) for p in ps[5:]]
    row = [
        [
            o.a,
            o.e,
            o.inc,
            o.l,
            o.pomega,
            neptune.l,
            np.linalg.norm(np.subtract(ps[5 + i].xyz, ps[4].xyz)),
        ]
        for i, o in enumerate(orbits)
    ]
    if not out:
        print("initial", row[0], neptune.a, (row[0][0] / neptune.a) ** 1.5, flush=True)
    times.append(sim.t)
    out.append(row)
    if len(out) % 5000 == 0:
        print(sim.t, flush=True)
np.savez_compressed(
    sys.argv[3],
    time=times,
    names=list(data["objects"]),
    track=out,
    energy_error=sim.energy() / E - 1,
)
print("end", sim.t, sim.energy() / E - 1)
