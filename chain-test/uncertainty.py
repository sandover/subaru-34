"""Compare offsets with the uncertainty of the 2015–16 and 2021 trajectory."""

import json
import sys
from pathlib import Path

import numpy as np
from astropy.time import Time

sys.path.insert(0, sys.argv[1])
import orbit as o

here = Path(__file__).resolve().parent


def read(file):
    return json.loads((here / file).read_text())


initial = read("anchor.json")
state = np.array(initial["state"])
epoch = initial["epoch"]
cfht = [r for r in read(sys.argv[2]) if r["band"] == "R"]
blanco = read("../blanco-2019/results.json")["candidate"]["results"]
targets = [
    {"t": Time(r["utc"]).mjd, "station": "568", "radec": r["radec_deg"]} for r in cfht
]
targets += [
    {"t": Time(r["utc"]).mjd, "station": "807", "radec": r["peak_radec_deg"]}
    for r in blanco
]
anchors = o.rows[7:21] + initial["positions"]
n = len(anchors)
t, obs, _, sky, basis = o.geometry(anchors + targets, o.sites(o.DATA / "sites.txt"))
predict = o.integrator(epoch, t - epoch, obs, 1.0)


def residual(s):
    return o.ARCSEC * np.einsum("nij,nj->ni", basis, predict(s) - sky)


steps = np.diag(o.scales * 2e-6)
J = np.stack(
    [(residual(state + d) - residual(state - d)) / 4e-6 for d in steps], axis=2
)
errors = residual(state)
result = {}
for label, sigmas, shared in [
    ("original_equal", [0.20] * 18, 0),
    ("published_errors", [0.20] * 14 + [0.35] * 4, 0.15),
]:
    # Keep the same fitted state. Propagate noise through the original equal-weight fit.
    gain = np.linalg.pinv(J[:n].reshape(-1, 6))
    V = np.diag(np.repeat(sigmas, 2) ** 2) + shared**2 * np.kron(
        np.equal.outer(np.floor(t[:n]), np.floor(t[:n])), np.eye(2)
    )
    cov = gain @ V @ gain.T
    result[label] = {}
    for key, idx in [("2012", slice(n, n + 4)), ("2019", slice(n + 4, None))]:
        delta = -errors[idx].mean(axis=0)
        slopes = J[idx].mean(axis=0)
        ellipse = slopes @ cov @ slopes.T
        peaks, field = (
            (cfht, "sigma_en_arcsec")
            if key == "2012"
            else (blanco, "conditional_sigma_en_arcsec")
        )
        variances = (
            np.sum(np.square([r[field] for r in peaks]), axis=0) / len(peaks) ** 2
        )
        combined = ellipse + np.diag(variances + 0.15**2)
        result[label][key] = {
            "combined_covariance": combined.tolist(),
            "combined_ellipse_radius": float(
                np.sqrt(delta @ np.linalg.solve(combined, delta))
            ),
            "mean_peak_minus_prediction_arcsec": delta.tolist(),
            "orbit_only_sigma_en_arcsec": np.sqrt(np.diag(ellipse)).tolist(),
            "orbit_only_axes_arcsec": np.sqrt(np.linalg.eigvalsh(ellipse)).tolist(),
            "orbit_only_covariance": ellipse.tolist(),
            "orbit_only_ellipse_radius": float(
                np.sqrt(delta @ np.linalg.solve(ellipse, delta))
            ),
        }
(here / "uncertainty.json").write_text(json.dumps(result, indent=2) + "\n")
