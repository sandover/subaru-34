"""Assess where OTHER Subaru reports fall on the night of the proposed return."""

from pathlib import Path
import gzip, sys, json
from collections import defaultdict
import numpy as np
from scipy.spatial import ConvexHull

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation/replay"))
from tracklets import read_row

sys.path.insert(0, sys.argv[2])
import orbit as o

here = Path(__file__).resolve().parent
fit = json.loads((here / "fit-3.json").read_text())
data = defaultdict(list)
dates = {}
with gzip.open(sys.argv[1], "rt", encoding="ascii", errors="replace") as stream:
    for row in stream:
        if (
            row[15:25] != "2016 09 07"
            or row[77:80] != "T09"
            or row[:12].strip() == "H489648"
        ):
            continue
        t, ra, dec = read_row(row, dates)
        if abs(ra - 353.23758) < 1.7 and abs(dec + 0.42153) < 1.7:
            data[t].append([ra, dec])
times = sorted(data)
g = [dict(t=t, station="T09", radec=[353.23758, -0.42153]) for t in times]
t, obs, *_ = o.geometry(g, o.sites(o.DATA / "sites.txt"))
xyz = o.integrator(fit["epoch"], t - fit["epoch"], obs, 1.0)(np.array(fit["state"]))
result = []
for stamp, (x, y, z) in zip(times, xyz):
    a = np.array([np.rad2deg(np.arctan2(y, x)) % 360, np.rad2deg(np.arcsin(z))])
    dist = (np.array(data[stamp]) - a) * [np.cos(np.deg2rad(a[1])), 1] * 3600
    separation = np.linalg.norm(dist, axis=1)
    local = dist[separation < 1800]
    hull = None
    if len(local) >= 3 and np.linalg.matrix_rank(local - local[0]) == 2:
        hull = bool((ConvexHull(local).equations[:, -1] < 0).all())
    result.append(
        dict(
            mjd=stamp,
            forecast=a.tolist(),
            closest_arcsec=float(separation.min()),
            within30arcmin=len(local),
            enclosed=hull,
        )
    )
    if len(local) > 0:
        print(stamp, len(local), round(separation.min(), 1), hull)
(here / "night.json").write_text(json.dumps(result, indent=2) + "\n")
