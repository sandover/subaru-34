"""Test the consistency of all six freely selected peaks against local sky."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
from astropy.time import Time

from measure import here, single

sample = json.loads((here / "inputs.json").read_text())["candidate"]
directions = sample["directions"]
radec = np.array([r["radec"] for r in directions])
origin = radec.mean(0)
scale = 3600 * np.array([np.cos(np.deg2rad(origin[1])), 1])
pred = (radec - origin) * scale
time = Time([r["utc"] for r in directions]).mjd
hours = (time - time.mean()) * 24
model = np.column_stack([np.ones(len(hours)), hours])

grid = np.arange(-200, 201, 10)
offsets = np.stack(np.meshgrid(grid, grid), axis=-1).reshape(-1, 2)
values = np.stack(
    [
        single(Path(sys.argv[1]), row, origin, sample["prior_flux_zp25"], offsets)
        for row in sample["frames"]
    ],
    axis=1,
)
valid = np.isfinite(values).all(axis=(1, 2))
offsets, values = offsets[valid], values[valid]
clean = values[:, :, 2].max(axis=1) < 10
positions = values[:, :, :2]
center = np.where((offsets == 0).all(1))[0].item()
original = json.loads((here / "results.json").read_text())["candidate"]["results"]
assert np.allclose(
    positions[center], [r["fixed_window_offset_en_arcsec"] for r in original]
)
rms = np.sqrt(np.mean(np.sum((positions - pred) ** 2, axis=2), axis=1))
fit = np.linalg.pinv(model) @ positions
rates = np.linalg.pinv(model) @ pred
other = np.arange(len(rms)) != center
with (here / "comparisons.csv").open("w") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(
        [
            "east_arcsec",
            "north_arcsec",
            "clean",
            "rms_arcsec",
            "east_arcsec_hour",
            "north_arcsec_hour",
        ]
    )
    for off, ok, score, rate in zip(offsets, clean, rms, fit[:, 1]):
        writer.writerow([*off, int(ok), score, *rate])
print("forecast and fit", rates, fit[center])
print("target", rms[center], clean[center])
for selection in (other, other & clean):
    print(
        "as close, total and minimum RMS",
        sum(rms[selection] <= rms[center]),
        selection.sum(),
        rms[selection].min(),
    )
