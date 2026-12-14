"""Revisit every image with just the pre-2019-test orbit."""

import json
import sys
from pathlib import Path

import numpy as np
import replay as r
from astropy.time import Time

sys.path.insert(0, sys.argv[1])
import orbit as o

archive = json.loads((r.here / "anchor.json").read_text())
images = json.loads((r.here / "inputs.json").read_text())
rows = [
    {
        "t": Time(im["midpoint"]).mjd,
        "station": "568" if im["date"].startswith("2012") else "807",
        "radec": im["sky"][0],
    }
    for im in images
]
# Check that the historical state still fits the Subaru and 2021 input positions.
checks = o.rows[7:21] + archive["positions"]
t, obs, _, directions, basis = o.geometry(rows + checks, o.sites(o.DATA / "sites.txt"))
solve = o.integrator(archive["epoch"], t - archive["epoch"], obs, 1.0)
xyz = solve(np.array(archive["state"]))
miss = np.linalg.norm(xyz - directions, axis=1) * o.ARCSEC
assert np.max(miss[len(rows) :]) < 1
assert np.max(miss[18:24]) < 0.001
data = r.defaultdict(lambda: r.defaultdict(list))
for row, (x, y, z) in zip(images, xyz):
    row["sky"] = [[np.degrees(np.arctan2(y, x)) % 360, np.degrees(np.arcsin(z))]]
    data[row["date"][:4]][row["date"]].append(row)
out = {
    year: r.season(nights, list(map(Path, sys.argv[2:])))
    for year, nights in data.items()
}
summary = {mode: r.combine(out, mode) for mode in ["search", "fixed"]}
summary["separation_from_primary_arcsec"] = miss[: len(rows)].tolist()
summary["anchor_errors_arcsec"] = miss[len(rows) :].tolist()
(r.here / "one-path.json").write_text(
    json.dumps(summary, indent=2, allow_nan=False) + "\n"
)
