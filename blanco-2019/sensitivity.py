"""Check the ordering and influence of the six individual peaks without refitting the images."""

import json
from itertools import permutations
from pathlib import Path

import numpy as np
from astropy.time import Time

here = Path(__file__).resolve().parent
sample = json.loads((here / "inputs.json").read_text())["candidate"]
rows = json.loads((here / "results.json").read_text())["candidate"]["results"]
ids = [r["exp"] for r in rows]
assert ids == [e["exp"] for e in sample["frames"]]
t = Time([row["utc"] for row in sample["directions"]]).mjd
assert np.all(np.diff(t) > 0)
assert np.max(abs(Time([row["utc"] for row in rows]).mjd - t)) * 86400 < 0.002
model = np.column_stack([np.ones(len(t)), 24 * (t - t.mean())])
radec = np.array([row["radec"] for row in sample["directions"]])
origin = radec.mean(0)
forecast = (radec - origin) * 3600 * [np.cos(np.deg2rad(origin[1])), 1]
peaks = np.array([r["fixed_window_offset_en_arcsec"] for r in rows])


def rms(offset):
    return np.sqrt(np.mean(np.sum(offset**2, axis=-1), axis=-1))


order = np.array(list(permutations(range(6))))
errors = rms(peaks[order] - forecast)
as_close = errors <= errors[0] + 1.0e-12
# The telescope returned to each of its three pointings after three exposures.
paired = np.all(order % 3 == np.arange(6) % 3, axis=1)
assert len(order) == 720 and paired.sum() == 8
summary = {
    "observed_forecast_rms_arcsec": errors[0],
    "orders": len(order),
    "as_close_including_original": int(as_close.sum()),
    "next_order_rms_arcsec": np.min(errors[1:]),
    "pointing_preserving_orders": int(paired.sum()),
    "as_close_within_pointings_including_original": int((as_close & paired).sum()),
    "fits": [],
}
for omit in [None, *ids]:
    keep = np.array([e != omit for e in ids])
    fit = np.linalg.lstsq(model[keep], peaks[keep], rcond=None)[0]
    residuals = peaks - model @ fit
    summary["fits"].append(
        {
            "omit": omit,
            "east_north_arcsec_hour": fit[1].tolist(),
            "retained_fit_rms_arcsec": rms(residuals[keep]),
            "retained_forecast_rms_arcsec": rms((peaks - forecast)[keep]),
            "omitted_prediction_miss_arcsec": None
            if omit is None
            else np.linalg.norm(residuals[~keep]),
        }
    )
(here / "sensitivity.json").write_text(
    json.dumps(summary, indent=2, allow_nan=False) + "\n"
)
