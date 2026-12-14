"""Score five sky-registered images with a fixed Gaussian filter."""

import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter

step = 0.2
width = 0.8 / 2.355 / step
y, x = np.mgrid[-36:37, -36:37]
grid = np.stack([x, y], axis=-1) * step
cov = np.array(visits[0]["all21"]["cov"])
region = np.einsum("...i,ij,...j->...", grid, np.linalg.inv(cov), grid) <= 9
depth = np.array([v["depth"] for v in visits[:5]])
weights = 5 * 10 ** (0.4 * (depth - 23.89))
template = np.exp(-0.5 * (x * x + y * y) / width**2)
norm = np.linalg.norm(template)
controls = [(16 * i, 16 * j) for i in range(-2, 3) for j in range(-2, 3) if i or j]


def score(images):
    # Each image uses east-right, north-up coordinates and local noise units.
    assert images.shape == (5, 73, 73)
    bad = ~np.isfinite(images)
    if maximum_filter(bad.any(axis=0), size=15)[region].any():
        return None
    z = (
        gaussian_filter(np.where(bad, 0, images), (0, width, width))
        * template.sum()
        / norm
    )

    def stack(a, b):
        w = weights[a:b]
        return np.einsum("i,ijk->jk", w, z[a:b]) / np.linalg.norm(w)

    a, b, total = stack(0, 2), stack(2, 5), stack(0, 5)
    i, j = np.unravel_index(np.argmax(np.where(region, total, -np.inf)), x.shape)
    return dict(
        x=int(x[i, j]),
        y=int(y[i, j]),
        a=float(a[i, j]),
        b=float(b[i, j]),
        total=float(total[i, j]),
        passes=bool(min(a[i, j], b[i, j]) >= 3 and total[i, j] >= 6),
    )


def challenge(seed=341218, n=250):
    rng = np.random.default_rng(seed)
    mags = ["blank", 23.56, 23.89, 24.39]
    truth = []
    results = []
    for k in rng.permutation(np.repeat(np.arange(len(mags)), n)):
        images = rng.standard_normal((5, 73, 73))
        dx, dy = rng.multivariate_normal([0, 0], cov) / step
        if k:
            star = np.exp(-0.5 * ((x - dx) ** 2 + (y - dy) ** 2) / width**2)
            images += (
                star * weights[:, None, None] * 10 ** (0.4 * (23.89 - mags[k])) / norm
            )
        truth.append((k, dx, dy))
        results.append(score(images))
    counts = {}
    for m, mag in enumerate(mags):
        hits = [
            np.hypot(r["x"] - dx, r["y"] - dy) * step
            for r, (k, dx, dy) in zip(results, truth)
            if k == m and r["passes"]
        ]
        counts[str(mag)] = dict(
            trials=n,
            passed=len(hits),
            within_04_arcsec=sum(int(h <= 0.4) for h in hits) if m else None,
        )
    return counts


def evaluate(stamps):
    # Require at least 19 usable control tracks. Do not remove bright contaminants.
    results = {p: score(stamps[p]) for p in [*controls, (0, 0)]}
    usable = [p for p in controls if results[p] is not None]
    if results[0, 0] is None or len(usable) < 19:
        return "inconclusive", results
    r = results[0, 0]
    higher = sum(results[p]["total"] >= r["total"] for p in usable)
    return ("inspect" if r["passes"] and higher == 0 else "no promotion"), results
