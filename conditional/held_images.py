"""Score the exact forecast in years excluded from each fit. No peak adjustment."""

from pathlib import Path
import json, sys
import numpy as np
from astropy.time import Time
from scipy.stats import rankdata

here = Path(__file__).resolve().parent
root = Path(sys.argv[1])
sys.path[:0] = [str(root / "chain-test"), str(root)]
import replay as r
import orbit as o
from collections import defaultdict

images = json.loads((r.here / "inputs.json").read_text())
folders = list(map(Path, sys.argv[2:]))
wide = np.load(here / "wide.npz")
r.centers = wide["centers"]
r.offsets = r.centers[:, None, :] + r.fine
r.strengths = (0,)
scores = []
dates = []
for year, omit in [("2012", 3), ("2017", 0), ("2018", 1), ("2019", 2)]:
    fit = json.loads((here / f"fit-{omit}.json").read_text())
    assert omit not in fit["training"] and not {19, 20}.intersection(fit["training"])
    series = [i for i in images if i["date"].startswith(year)]
    rows = [
        dict(
            t=Time(im["midpoint"]).mjd,
            station="568" if year == "2012" else "807",
            radec=im["sky"][0],
        )
        for im in series
    ]
    t, obs, *_ = o.geometry(rows, o.sites(o.DATA / "sites.txt"))
    # Include the fit epoch so the planetary interpolation spans the whole integration.
    xyz = o.integrator(
        fit["epoch"], np.r_[t - fit["epoch"], 0.0], np.vstack([obs, o.obs[7]]), 1.0
    )(np.array(fit["state"]))[:-1]
    nights = defaultdict(list)
    for im, (x, y, z) in zip(series, xyz):
        im["sky"] = [[np.degrees(np.arctan2(y, x)) % 360, np.degrees(np.arcsin(z))]]
        nights[im["date"]].append(im)
    for d, frames in sorted(nights.items()):
        print(d, flush=True)
        dates.append(d)
        scores.append(next(r.maps(frames, folders))[0, :, 40])
assert np.array_equal(dates, wide["dates"])
scores = np.stack(scores)
scores[~np.isfinite(wide["scores"]).all(axis=2)] = np.nan
np.savez_compressed(
    here / "held-maps.npz", scores=scores, dates=dates, centers=r.centers
)
out = {}
for mode in ("available", "selected"):
    x = scores.copy()
    if mode == "selected":
        x[~np.isin(dates, ["2012-07-18", "2017-11-15", "2018-09-17", "2019-09-04"])] = (
            np.nan
        )
    year = np.array([d[:4] for d in dates])
    yearly = np.array(
        [
            np.where(np.isfinite(x[year == y]), x[year == y], -np.inf).max(axis=0)
            for y in np.unique(year)
        ]
    )
    valid = np.isfinite(yearly).all(axis=0)
    assert valid[0]
    ranks = rankdata(-yearly[:, valid], axis=1, method="max")
    costs = ranks.max(axis=0)
    out[mode] = dict(
        controls=int(valid.sum() - 1),
        scores=yearly[:, 0].tolist(),
        ranks=ranks[:, 0].tolist(),
        matches=int(sum(costs[1:] <= costs[0])),
        best_dates=[
            np.array(dates)[year == y][np.nanargmax(x[year == y, 0])]
            for y in np.unique(year)
        ],
    )
print(out, flush=True)
(here / "held-scores.json").write_text(json.dumps(out, indent=2) + "\n")
