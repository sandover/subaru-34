"""Repeat the original all-station search, one row per catalog."""

import ctypes as ct
import json
import sys
from pathlib import Path

import core
from core import ARCSEC, MU, distance, fit_tracks, np, points, predict, rms

BANDS = [(20, 80), (90, 240)]
RADII = np.r_[np.arange(24, 61), np.arange(62, 101, 2), np.arange(105, 201, 5)].astype(
    float
)
SHA = "d45c020780f4dc6cd05d3f06a5ea70ddfb01b8bb82241ee79e7041a0772d4992"


def shifts(band, draw, keys):
    if not draw:
        return np.zeros((len(keys), 2))
    rng = np.random.default_rng([341215, band, draw])
    lo, hi = BANDS[band]
    theta = rng.uniform(0, 2 * np.pi, len(keys))
    length = np.sqrt(rng.uniform(lo**2, hi**2, len(keys)))
    return np.c_[np.cos(theta) * length, np.sin(theta) * length]


def axes(angles):
    ra, dec = angles.T
    x, y, c, s = np.cos(ra), np.sin(ra), np.cos(dec), np.sin(dec)
    return np.c_[x * c, y * c, s], np.stack(
        (np.c_[-y, x, x * 0], np.c_[-x * s, -y * s, c]), axis=1
    )


def setup(path, geo, lib):
    global tracks, keys, group, phase, times, obs, vel, rates, tol, screen
    inventory = json.loads(Path(path).read_text())
    assert inventory["sha256"] == SHA
    tracks = inventory["tracks"]
    keys, group = np.unique(
        [f"{r['station']}.{r['night']}" for r in tracks], return_inverse=True
    )
    phase = np.deg2rad([r["radec"] for r in tracks])
    rates = np.array([r["rate"] for r in tracks])
    tol = np.clip(0.85 + 2 * np.array([r["rate_error"] for r in tracks]), 1.35, 3.5)
    with np.load(geo) as z:
        idx = {k: i for i, k in enumerate(zip(z["station"], z["utc"]))}
        t, p, v = z["t"], z["p"], z["v"]

    def cached(rows, locations):
        k = [idx[r["station"], r["t"]] for r in rows]
        return t[k], p[k], v[k], *axes(np.deg2rad([r["radec"] for r in rows]))

    core.geometry = cached
    times, obs, vel, *_ = cached(tracks, None)
    assert np.all(np.diff(times) >= 0)
    screen = ct.CDLL(lib).screen
    screen.argtypes = [ct.c_int, ct.c_int] + [ct.c_void_p] * 4 + [ct.c_int, ct.c_void_p]


def replay(band, draw):
    xy = shifts(band, draw, keys)[group]
    delta = xy / ARCSEC / np.c_[np.cos(phase[:, 1]), np.ones(len(phase))]
    sky, basis = axes(phase + delta)
    d = distance(obs[:, None, :], sky[:, None, :], RADII)
    proj = np.einsum("nij,nj->ni", basis, vel)
    estimate = proj[:, None, :] + rates[:, None, :] * d[:, :, None] * 24 / ARCSEC
    allowed = (
        np.linalg.norm(estimate, axis=-1)
        < 1.12 * np.sqrt(2 * MU / RADII) + 1.2 * d * 24 / ARCSEC
    )
    ids = np.flatnonzero(allowed.any(axis=1))
    data = np.ascontiguousarray(
        np.c_[times, obs, vel, sky, basis.reshape(-1, 6), rates, tol][ids]
    )
    mask = np.ascontiguousarray(allowed[ids], dtype=np.uint8)
    out = np.empty((200000, 5))
    counts = np.zeros(5, dtype=np.int64)
    n = screen(
        len(ids),
        len(RADII),
        data.ctypes.data,
        RADII.ctypes.data,
        mask.ctypes.data,
        out.ctypes.data,
        len(out),
        counts.ctypes.data,
    )
    assert n >= 0
    best = {}
    for i, k, j, err, r in out[:n]:
        key = tuple(map(int, ids[[int(i), int(k), int(j)]]))
        if key not in best or err < best[key][0]:
            best[key] = err, r

    def shift(i):
        tr = tracks[i]
        a = np.rad2deg(delta[i])
        return dict(
            tr,
            radec=(tr["radec"] + a).tolist(),
            observations=(tr["observations"] + np.r_[0, a]).tolist(),
        )

    fits = []
    for triple, (_, r) in sorted(best.items(), key=lambda item: item[1][0]):
        if len({(tracks[i]["station"], tracks[i]["id"]) for i in triple}) == 1:
            continue
        rows = list(map(shift, triple))
        score = fit_tracks(rows, None, (r, 30, 75))["rms_arcsec"]
        rec = dict(indices=triple, joint=score)
        fits.append(rec)
        if score <= 1:
            fit = fit_tracks(rows[::2], None, (26, 40, 60, 95, 150, 195))
            rec["middle"] = rms(predict(fit, points(rows[1:2]), None))
    return dict(
        band=band,
        draw=draw,
        compatible=len(ids),
        counts=counts.tolist(),
        triples=len(best),
        cross=len(fits),
        joint=sum("middle" in f for f in fits),
        passed=[f for f in fits if f.get("middle", 1) <= 0.75],
    )


if __name__ == "__main__":
    setup(*sys.argv[1:4])
    for i in range(*map(int, sys.argv[4:])):
        print(
            json.dumps(
                replay(int(i > 256), i - 256 if i > 256 else i), allow_nan=False
            ),
            flush=True,
        )
