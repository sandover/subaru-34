"""Predict each year from the remaining reference positions. Keep 2012 out."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from astropy.time import Time

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
import orbit as o

with (here.parent / "astrometry/filed-2012.psv").open() as stream:
    filed = list(csv.DictReader(stream, delimiter="|"))
assert len(filed) == 4 and all(r["stn"] == "T14" for r in filed)
extra = [
    dict(t=Time(r["obsTime"]).mjd, station=r["stn"],
         radec=[float(r["ra"]), float(r["dec"])])
    for r in filed
]
np.testing.assert_allclose([r["t"] for r in extra], [r["t"] for r in o.rows[21:]],
                           atol=1e-8, rtol=0)
locations = o.sites(o.DATA / "sites.txt") | o.sites(here / "T14.txt")
times, observer, _, sky, basis = o.geometry(o.rows[:21] + extra, locations)
project = o.integrator(o.epoch, times - o.epoch, observer, 1.0)
years = np.array([int(r["utc"][:4]) for r in o.records])
nights = np.array([r["utc"][:10] for r in o.records])
sigmas = [float(r["sigma_arcsec"]) for r in o.records[:21]]
errors = np.r_[np.repeat(sigmas, 2),
               [float(r[k]) for r in filed for k in ("rmsRA", "rmsDec")]]
reference = json.loads((here.parent / "results/orbit.json").read_text())["first_21"]
start = (np.array(reference["state_au_au_per_day"]) - o.seed) / o.scales


def residual(x):
    rays = project(o.seed + x * o.scales)
    return o.ARCSEC * np.einsum("ijk,ik->ij", basis, rays - sky).ravel()


def derivative(x):
    h = 2e-6
    return np.stack([(residual(x + e) - residual(x - e)) / (2*h)
                     for e in h * np.eye(6)], axis=1)


def components(selection):
    return np.flatnonzero(np.repeat(selection, 2))


def predict(year, common, jac):
    train = components((years != year) & (years != 2012))
    test = components(years == year)
    covariance = np.diag(errors**2) + common**2 * np.kron(
        nights[:, None] == nights, np.eye(2))
    lower = np.linalg.cholesky(covariance[np.ix_(train, train)])
    x = start.copy()
    # Hold the reference derivative fixed, but reintegrate every correction.
    design = np.linalg.solve(lower, jac[train])
    assert np.linalg.matrix_rank(design) == 6
    inverse = np.linalg.pinv(design)
    for _ in range(10):
        step = inverse @ np.linalg.solve(lower, residual(x)[train])
        x -= step
        if np.linalg.norm(design @ step) < 1e-5:
            break
    else:
        raise RuntimeError("fit did not converge")
    delta = residual(x)[test]
    propagated = jac[test] @ inverse
    forecast = propagated @ propagated.T + covariance[np.ix_(test, test)]
    distances = np.linalg.norm(delta.reshape(-1, 2), axis=1)
    return dict(year=int(year), common_arcsec=common, training_positions=len(train)//2,
                tested=[o.records[i]["id"] if i < 21 else filed[i-21]["obsTime"]
                        for i in np.flatnonzero(years == year)],
                east_north_arcsec=delta.reshape(-1, 2).tolist(),
                maximum_arcsec=float(max(distances)),
                rms_arcsec=float(np.sqrt(np.mean(distances**2))),
                prediction_cost=float(delta @ np.linalg.solve(forecast, delta)),
                dimensions=len(test), prediction_covariance_arcsec2=forecast.tolist())


jac = derivative(start)
rows = []
for common in (0., 0.15):
    for year in sorted(set(years)):
        row = predict(year, common, jac)
        rows.append(row)
        print(common, year, row["rms_arcsec"], row["maximum_arcsec"],
              row["prediction_cost"], row["dimensions"], flush=True)
assert len(rows) == 14
assert sum(len(r["tested"]) for r in rows) == 50
if "--verify" in sys.argv:
    saved = json.loads((here / "results.json").read_text())
    assert len(rows) == len(saved)
    for new, old in zip(rows, saved, strict=True):
        for name in ("year", "tested", "dimensions", "common_arcsec", "training_positions"):
            assert new[name] == old[name]
        for name in ("east_north_arcsec", "maximum_arcsec", "rms_arcsec",
                     "prediction_covariance_arcsec2", "prediction_cost"):
            np.testing.assert_allclose(new[name], old[name], atol=0.001, rtol=0)
else:
    (here / "results.json").write_text(json.dumps(rows, indent=2, allow_nan=False) + "\n")
