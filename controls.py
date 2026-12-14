"""Five independent local sky patches per mock orbit. No archive requests."""

import numpy as np
import orbit

rng = np.random.default_rng(3405)
# Linear response of the five-night fit to a new set of measured offsets.
fit = orbit.fit(5)
p = (np.array(fit["state_au_au_per_day"]) - orbit.seed) / orbit.scales
j = orbit.jac(p)
w = 1 / np.repeat([float(r["sigma_arcsec"]) for r in orbit.records[:5]], 2)
propagate = j[14:42] @ np.linalg.pinv(j[:10] * w[:, None]) * w
base = orbit.residual(p)[14:42]
y, x = np.mgrid[-10:11, -10:11]
use = x * x + y * y <= 100
x, y = x[use], y[use]
maps = np.load("data/fields.npz")
print("Control patches and artificial sources, 5000 trials each")
# Smoothed field samples span 50 arcsec. Keep the central 5 arcsec clear.
centers = np.arange(30, 471, 25)
a, b = np.meshgrid(centers, centers)
keep = np.hypot(a - 250, b - 250) > 50
patches = []
for k in range(1, 6):
    m = maps[f"D{k}"]
    patches.append(m[b[keep, None] + y, a[keep, None] + x])
sky = np.stack(patches)
print("patches per date", sky.shape[1])


def peaks(values):
    i = values.argmax(axis=-1)
    return np.stack([-x[i], y[i]], axis=-1) * 0.1, values.max(axis=-1)


def misses(delta):
    subaru = base + delta.reshape(-1, 10) @ propagate.T
    return np.linalg.norm(subaru.reshape(-1, 14, 2), axis=-1).max(axis=1)


target = np.stack([maps[f"D{k}"][250 + y, 250 + x] for k in range(1, 6)])

delta, strength = peaks(target)
limit = misses(delta)[0]
print("target peak scores", strength.round(2), "max miss", misses(delta).round(3))
# Use the same background draws for both trials.
for signal in [0, 5]:
    if not signal:
        draws = rng.integers(sky.shape[1], size=(5000, 5))
    values = sky[np.arange(5), draws] + signal * np.exp(-(x * x + y * y) / 32)
    offsets, z = peaks(values)
    good = misses(offsets) <= limit
    print(
        "added",
        signal,
        "geometry",
        good.sum(),
        "also all peaks >=3",
        np.sum(good & (z.min(axis=1) >= 3)),
    )
    assert (good.sum(), np.sum(good & (z.min(axis=1) >= 3))) == {0: (193, 0), 5: (1538, 1465)}[signal]
