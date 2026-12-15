"""Rank all allowed dates and paths identically at each complete sky location."""

import json, sys
from pathlib import Path
import numpy as np
from scipy.stats import rankdata

here = Path(__file__).resolve().parent
mode = sys.argv[1] if len(sys.argv) > 1 else "all"
a = np.load(here / ("maps.npz" if mode == "all" else "wide.npz"))
scores, paths, centers, dates = [a[k] for k in ("scores", "paths", "centers", "dates")]
years = np.array([d[:4] for d in dates])
unique = np.unique(years)
good = np.isfinite(scores).all(axis=2)
if mode == "selected":
    dates_used = np.isin(
        dates, ["2012-07-18", "2017-11-15", "2018-09-17", "2019-09-04"]
    )
    valid = good[dates_used].all(axis=0)
    scores = scores[dates_used][:, valid]
    centers = centers[valid]
    paths = np.unique(paths[:, dates_used], axis=0)
    dates = dates[dates_used]
    years = years[dates_used]
elif mode == "available":
    scores[~good] = -np.inf
else:
    assert mode == "all"
print(mode, len(centers), centers.min(0), centers.max(0))
n = len(centers)
output = {}


def compare(name, grid, free=False):
    per = np.stack([scores[i][:, grid[:, i]] for i in range(len(dates))])
    annual = np.stack([per[years == y].max(axis=0) for y in unique])
    if free:
        annual = annual.max(axis=2, keepdims=True)
    # All translations compete over the same set of permitted paths.
    ranks = np.array(
        [rankdata(-row, method="max").reshape(row.shape) / row.size for row in annual]
    )
    result = {}
    for omit in ["none", *unique]:
        cost = ranks[unique != omit].max(axis=0)
        best = cost.min(axis=1)
        j = int(cost[0].argmin())
        matches = np.where(best[1:] <= best[0])[0] + 1
        result[omit] = dict(
            hits=len(matches),
            controls=n - 1,
            worst=float(best[0]),
            shifts=centers[matches].tolist(),
            annual=ranks[:, 0, j].tolist(),
            score=annual[:, 0, j].tolist(),
            path=grid[j].tolist() if not free else None,
        )
    print(name, [v["hits"] for v in result.values()], result["none"]["annual"])
    output[name] = result


for radius in [0, 2, 4]:
    offsets = np.array(
        [j for j in range(81) if max(abs(j // 9 - 4), abs(j % 9 - 4)) <= radius]
    )
    grid = np.repeat(offsets[:, None], len(dates), axis=1)
    compare("shared_" + str(radius), grid)
    if radius:
        compare("free_" + str(radius), grid, True)
compare("correlated", paths)
(here / f"pixel-{mode}.json").write_text(json.dumps(output, indent=2) + "\n")
