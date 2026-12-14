"""Propagate every usable nominal orbit directly to all three anchors."""

import csv
from pathlib import Path
from astropy.time import Time
import numpy as np
from survey import sim, kernel, c, s, selected, epoch

data = {
    r["id"]: r for r in csv.DictReader(open("../data/positions.csv"))
}
ids = ["D3", "H430117-6", "C1"]
initial = sim.t
errors = []
for key in ids:
    row = data[key]
    t = Time(float(row["mjd_utc"]), format="mjd").tdb.jd
    sim.integrate(initial + (t - epoch) / 365.25)
    xyz = np.empty((sim.N, 3))
    v = np.empty_like(xyz)
    sim.serialize_particle_data(xyz=xyz, vxvyvz=v)
    earth = (kernel[0, 3].compute(t) + kernel[3, 399].compute(t)) / 149597870.7
    eq = np.array([[1, 0, 0], [0, c, s], [0, -s, c]])
    ray = xyz[5:] @ eq - earth
    ray -= (
        v[5:]
        @ eq
        * (np.linalg.norm(ray, axis=1, keepdims=True) / (173.14463267 * 365.25))
    )
    ray /= np.linalg.norm(ray, axis=1, keepdims=True)
    a, b = np.radians([float(row[k]) for k in ["ra_deg", "dec_deg"]])
    target = np.array([np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)])
    errors.append(
        7200 * np.degrees(np.arcsin(np.linalg.norm(ray - target, axis=1) / 2))
    )
err = np.array(errors).T
assert max(err[0]) < 1
with Path("matches.csv").open("w") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["object", *ids, "worst_arcsec"])
    names = ["Subaru 34"] + [r["pdes"] for r in selected]
    for i in np.argsort(err.max(axis=1))[:11]:
        w.writerow([names[i], *np.round(err[i], 3), round(err[i].max(), 3)])
