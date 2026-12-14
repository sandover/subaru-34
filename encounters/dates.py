"""Compare each catalog path with Subaru 34 when observers saw that object."""

from collections import defaultdict
from datetime import date
import csv
import numpy as np
from survey import sim, epoch, kernel, selected, c, s

groups = defaultdict(list)
for index, obj in enumerate(selected, 6):
    for key in {obj["first_obs"], obj["last_obs"]}:
        if key and "?" not in key:
            groups[key].append(index)
base = sim.t
eq = np.array([[1, 0, 0], [0, c, s], [0, -s, c]])
matches = []
for day in sorted(groups, reverse=True):
    t = 2451545.0 + (date.fromisoformat(day) - date(2000, 1, 1)).days
    if t < 2433300:
        continue
    sim.integrate(base + (t - epoch) / 365.25)
    earth = (kernel[0, 3].compute(t) + kernel[3, 399].compute(t)) / 149597870.7
    ids = groups[day]
    points = [sim.particles[i] for i in [5] + ids]
    ray = np.array([p.xyz for p in points]) @ eq - earth
    ray -= (
        np.array([p.vxyz for p in points])
        @ eq
        * (np.linalg.norm(ray, axis=1, keepdims=True) / (173.14463267 * 365.25))
    )
    ray /= np.linalg.norm(ray, axis=1, keepdims=True)
    sep = 7200 * np.degrees(np.arcsin(np.linalg.norm(ray[1:] - ray[0], axis=1) / 2))
    for i, d in zip(ids, sep):
        obj = selected[i - 6]
        matches.append((d, obj["pdes"], day, obj["data_arc"]))
print(len(matches), len(set(r[1] for r in matches)), len(groups))
with open("at_observation.csv", "w") as stream:
    w = csv.writer(stream, lineterminator="\n")
    w.writerow(["separation_arcsec", "name", "date_noon", "arc_days"])
    for d, name, day, arc in sorted(matches)[:30]:
        w.writerow([round(d, 3), name, day, arc])

# The MPC observations API could not resolve this short-arc designation.
for d, name, day, arc in matches:
    if name == "2026 RY158":
        print(name, day, round(d / 3600, 3), "deg (nominal only)")
