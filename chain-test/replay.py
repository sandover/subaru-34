"""Replay the choice of follow-up images and paths on translated real sky."""

import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, map_coordinates

here = Path(__file__).resolve().parent
centers = np.array(
    [(0, 0)]
    + [
        (a, b)
        for a in range(-120, 121, 6)
        for b in range(-120, 121, 6)
        if np.hypot(a, b) >= 12
    ]
)
fine = np.array([(a, b) for a in range(-4, 5) for b in range(-4, 5)]) * 0.3
offsets = centers[:, None, :] + fine
strengths = (0, 3, 6)


def chip(row, folders):
    path = next(d / row["file"] for d in folders if (d / row["file"]).exists())
    if hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
        raise ValueError(f"Changed image {path}")
    image, h = fits.getdata(path, 1, header=True)
    sigma = row["sigma"] if "sigma" in row else h["FWHM"] / 2.355
    work = image.astype(float)
    work -= np.nanmedian(work)
    work[~np.isfinite(work)] = 0
    data = gaussian_filter(work, sigma) - gaussian_filter(work, 10)
    w = WCS(h, naxis=2)

    def project(sky):
        xy = w.all_world2pix(np.reshape(sky, (-1, 2)), 0, quiet=True)
        if "coef" in row:
            u, v = ((xy - row["origin"]) / 1000).T
            xy += (
                np.column_stack([np.ones_like(u), u, v, u * u, u * v, v * v])
                @ row["coef"]
            )
        return xy.reshape(np.shape(sky))

    def sample(locations):
        # Use the same on-chip transformation for a plant and an empty field.
        scale = 3600 * np.array([np.cos(np.deg2rad(row["sky"][0][1])), 1])
        base = project(row["sky"][0:1])[0]
        values, responses = [], []
        for sky in locations:
            xy = project(sky + offsets / scale)
            ok = ((xy > 20) & (xy < np.array(data.shape[::-1]) - 21)).all(axis=2)
            if "coef" in row:
                ok &= (xy[:, :, 0] > 52) & (xy[:, :, 0] < 2060) & (xy[:, :, 1] < 4591)
            f = map_coordinates(data, xy.transpose(2, 0, 1)[::-1], order=1)
            f[~ok] = np.nan
            blank = f[1:, 40]
            med = np.nanmedian(blank)
            noise = 1.4826 * np.nanmedian(abs(blank - med))
            assert noise > 0
            values.append((f - med) / noise)
            # A Gaussian point filtered by a Gaussian of identical width.
            d2 = ((project(sky + fine / scale) - base) ** 2).sum(axis=-1)
            responses.append(np.exp(-d2 / (4 * sigma**2)))
        return np.array(values), np.array(responses)[:, None, :]

    return sample


def maps(rows, folders):
    moving = rows[0]["date"][:4] in ("2012", "2019")
    # Use the last red image against every early image in 2012, and
    # the three repeated camera pointings in 2019.
    pairs = [(0, 3), (1, 3), (2, 3)] if len(rows) == 4 else [(0, 3), (1, 4), (2, 5)]
    values = []
    for i, row in enumerate(rows):
        sample = chip(row, folders)
        own, response = sample(row["sky"])
        if moving:
            other = next(b if i == a else a for a, b in pairs if i in (a, b))
            if i == 3 and len(rows) == 4:
                others = [sample(r["sky"]) for r in rows[:3]]
                fixed, spill = (
                    np.mean([v[0] for v in others], axis=0),
                    np.mean([v[1] for v in others], axis=0),
                )
            else:
                fixed, spill = sample(rows[other]["sky"])
            own -= fixed
            response -= spill
        values.append((own, response))
    for amp in strengths:
        x = np.stack([v + amp * r for v, r in values])
        if moving:
            yield np.minimum(x[:3].mean(axis=0), x[3:].mean(axis=0))
        else:
            yield np.clip(x, -4, 4).sum(axis=0) / np.sqrt(len(rows))


def season(nights, folders):
    dates = sorted(nights)
    scores = [list(maps(nights[d], folders)) for d in dates]
    # axes: date, strength, forecast, center, fine offset
    grid = np.stack(scores)
    valid = np.isfinite(grid).all(axis=(0, 1, 2, 4))
    assert valid[0] and valid.sum() > 30
    out = {}
    for label, idx in [("search", np.arange(len(fine))), ("fixed", [40])]:
        scores = grid[:, :, :, valid, :][..., idx].transpose(1, 3, 0, 2, 4)
        # In the plant test add one source to the known return date only.
        date = next(
            d
            for d in dates
            if d in ("2012-07-18", "2017-11-15", "2018-09-17", "2019-09-04")
        )
        for k, d in enumerate(dates):
            if d != date:
                scores[1:, :, k] = scores[0, :, k]
        flat = scores.reshape(len(strengths), valid.sum(), -1)
        peaks = flat.max(axis=-1)
        n, branch, j = np.unravel_index(flat.argmax(axis=-1), scores.shape[2:])
        primary = np.array(nights[date][0]["sky"])
        shifts = (primary - primary[0]) * 3600 * [np.cos(np.deg2rad(primary[0, 1])), 1]
        delta = fine[np.array(idx)[j]] + shifts[branch]
        close = (n == dates.index(date)) & (np.linalg.norm(delta, axis=-1) <= 0.6)
        out[label] = {
            "scores": peaks[0],
            "date": dates[n[0, 0]],
            "branch": int(branch[0, 0]),
            "offset_arcsec": fine[idx[j[0, 0]]].tolist(),
            "plants": {
                str(a): {
                    "localized": int(close[i, 1:].sum()),
                    "as_strong_and_localized": int(
                        (close[i, 1:] & (peaks[i, 1:] >= peaks[0, 0])).sum()
                    ),
                }
                for i, a in enumerate(strengths)
            },
        }
    return valid, out


def combine(results, mode):
    rng = np.random.default_rng(34014)
    trials = 10000
    summary = {}
    ranks = {}
    for year, (ok, tests) in results.items():
        z = tests[mode].copy()
        scores = z.pop("scores")
        tail = (len(scores) - np.searchsorted(np.sort(scores), scores)) / len(scores)
        ranks[year] = np.full(len(ok), np.nan)
        ranks[year][ok] = tail
        summary[year] = dict(
            **z,
            score=float(scores[0]),
            controls=len(scores) - 1,
            at_least_as_high=int(sum(scores[1:] >= scores[0])),
            tail=float(tail[0]),
        )
    tests = {}
    for omit in [None, *ranks]:
        rows = np.array([r for y, r in ranks.items() if y != omit])
        limit = rows[:, 0].max()
        coherent = np.nanmax(
            rows[:, 1:][:, np.isfinite(rows[:, 1:]).all(axis=0)], axis=0
        )
        pools = [r[1:][np.isfinite(r[1:])] for r in rows]
        simulated = np.stack([rng.choice(pool, trials) for pool in pools]).max(axis=0)
        tests[omit or "all"] = {
            "worst_tail": float(limit),
            "draws": trials,
            "matches": int(sum(simulated <= limit)),
            "exact_resampling_fraction": float(
                np.prod([np.mean(p <= limit) for p in pools])
            ),
            "coherent_count": len(coherent),
            "coherent_matches": int(sum(coherent <= limit)),
        }
    return {"years": summary, "omit": tests}


if __name__ == "__main__":
    images = defaultdict(lambda: defaultdict(list))
    for row in json.loads((here / "inputs.json").read_text()):
        images[row["date"][:4]][row["date"]].append(row)
    results = {}
    for y, nights in images.items():
        print(y, flush=True)
        results[y] = season(nights, list(map(Path, sys.argv[1:])))
    output = {mode: combine(results, mode) for mode in ["search", "fixed"]}
    (here / "results.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n"
    )
