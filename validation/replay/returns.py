"""Search across seasons with the distance and radial speed allowed by each short arc."""

import argparse
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from datetime import date
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from catalog import SHA, shifts
from core import ARCSEC, LIGHT_SPEED, MU, approximate, geometry, model, points, sites
from tracklets import SYSTEM_EPOCH, read_row

CUT = 2.0
RADIAL = np.r_[-0.999, -0.97, np.linspace(-0.9, 0.9, 19), 0.97, 0.999]


def profile(track, locations):
    t, obs, _, sky, axes = geometry(points(track), locations)
    dt = t - t[0]
    grid = np.unique(
        np.r_[
            np.geomspace(0.02, 10, 24), np.arange(11, 100, 0.5), np.arange(100, 201, 5)
        ]
    )
    results = []
    for delta in grid:
        center = obs[0] + delta * sky[0]
        escape = np.sqrt(2 * MU / np.linalg.norm(center))
        rough = (obs[-1] + delta * sky[-1] - center) / dt[-1] / escape
        rough -= sky[0] * np.dot(rough, sky[0])
        rough /= max(1, np.linalg.norm(rough) / 0.92)
        guess = np.r_[0.0, 0.0, rough / np.sqrt(1 - np.dot(rough, rough))]

        def state(x):
            ray = sky[0] + x[:2] @ axes[0] / ARCSEC
            p = obs[0] + delta * ray / np.linalg.norm(ray)
            return np.r_[
                p, x[2:] * np.sqrt(2 * MU / (np.linalg.norm(p) * (1 + x[2:] @ x[2:])))
            ]

        def residual(x):
            return ((approximate(state(x), dt, obs) - sky) * ARCSEC).ravel()

        trial = least_squares(residual, guess, x_scale=[2, 2, 1, 1, 1], max_nfev=65)
        best = state(trial.x)
        exact = (model(best, dt, obs) - sky) * ARCSEC
        results.append(
            [float(np.linalg.norm(best[:3])), float(np.sqrt(np.sum(exact**2) / len(t)))]
        )
    return results


def chord(a, b):
    return np.linalg.norm(a - b, axis=-1) * ARCSEC


def night_index(station, t):
    return int(t + (local_noon[station] if args.local_night else -0.5))


def propagate(states, dt, observers):
    """Batched two-body universal variables with retarded light time."""
    states = np.asarray(states)
    dt = np.asarray(dt)
    r, v = states[:, None, :3], states[:, None, 3:]
    radius = np.linalg.norm(r, axis=-1)
    rv = np.sum(r * v, axis=-1) / np.sqrt(MU)
    alpha = 2 / radius - np.sum(v * v, axis=-1) / MU
    emitted = dt[None, :] - radius / LIGHT_SPEED
    for _ in range(3):
        target = emitted * np.sqrt(MU)
        chi = target / radius
        for _ in range(18):
            z = np.maximum(alpha * chi**2, 0)
            q = np.sqrt(z)
            c = 0.5 * np.sinc(q / (2 * np.pi)) ** 2
            s = np.full_like(q, 1 / 6)
            large = q > 0.04
            s[large] = (q[large] - np.sin(q[large])) / q[large] ** 3
            s[~large] += -z[~large] / 120 + z[~large] ** 2 / 5040
            deriv = rv * chi * (1 - z * s) + (1 - alpha * radius) * chi**2 * c + radius
            err = (
                rv * chi**2 * c
                + (1 - alpha * radius) * chi**3 * s
                + radius * chi
                - target
            )
            step = np.clip(err / deriv, -15, 15)
            if np.max(abs(step)) < 2e-11:
                break
            chi -= step
        f = 1 - chi**2 * c / radius
        g = emitted - chi**3 * s / np.sqrt(MU)
        vec = f[:, :, None] * r + g[:, :, None] * v - observers
        dist = np.linalg.norm(vec, axis=-1)
        emitted = dt - dist / LIGHT_SPEED
    return vec / dist[:, :, None]


def fit_family(key, training):
    time, obs, _, sky, axes = geometry(points(training), locations)
    dt = time - time[0]
    center = obs[0]
    ray = sky[0]
    tangent = axes[0]
    radii = np.asarray([r for r, rms in profiles[key] if rms <= CUT])
    low, high = np.floor(min(radii)) - 1.5, np.ceil(max(radii)) + 1.5
    grid = np.arange(low, high + 0.25, 0.5)
    best = []
    for r in grid:
        # Use heliocentric radius for the grid; solve the corresponding topocentric range.
        projection = center @ ray
        distance = np.sqrt(r * r - center @ center + projection**2) - projection
        p0 = center + distance * ray
        speed = np.sqrt(2 * MU / r)
        linear = ((obs[-1] + distance * sky[-1] - p0) / dt[-1]) @ tangent.T
        for fraction in RADIAL:
            transverse_limit = np.sqrt(1 - fraction**2) * speed
            estimate = linear / transverse_limit
            estimate *= min(1, 0.93 / max(np.linalg.norm(estimate), 0.93))

            def state(x):
                new_ray = ray + x[:2] @ tangent / ARCSEC
                pos = center + distance * new_ray / np.linalg.norm(new_ray)
                tan_v = x[2:] / np.sqrt(1 + x[2:] @ x[2:])
                vel = fraction * speed * ray + transverse_limit * (tan_v @ tangent)
                return np.r_[pos, vel]

            def residual(x):
                return ((approximate(state(x), dt, obs) - sky) * ARCSEC).ravel()

            guess = np.r_[0.0, 0.0, estimate / np.sqrt(1 - estimate @ estimate)]
            trial = least_squares(residual, guess, x_scale=[2, 2, 1, 1], max_nfev=30)
            fit_rms = np.linalg.norm(trial.fun) / np.sqrt(len(dt))
            if fit_rms <= CUT:
                best.append((fit_rms, r, fraction, state(trial.x)))
    return float(time[0]), best


def local_geometry(rows):
    times, observers, observer_v, sky, basis = geometry(rows, locations)
    return times, observers, observer_v, sky, basis


def recenter(state, epoch, geo):
    t, obs, _, sky, _ = geo
    return (propagate(np.array([state]), t - epoch, obs)[0] - sky) * ARCSEC


def refine(state, epoch, training_geo, extra_geo):
    tr_t, tr_obs, _, tr_sky, _ = training_geo
    ex_t, ex_obs, _, ex_sky, _ = extra_geo
    days = np.r_[tr_t, ex_t] - epoch
    obs = np.r_[tr_obs, ex_obs]
    sky = np.r_[tr_sky, ex_sky]
    p0 = state[:3]
    v0 = state[3:]
    escape = np.sqrt(2 * MU / np.linalg.norm(p0))
    scaled = v0 / escape
    scaled *= min(1, 0.998 / max(0.998, np.linalg.norm(scaled)))
    shifted_v = scaled / np.sqrt(1 - scaled @ scaled)

    def unpack(x):
        p = p0 + x[:3] * 0.01
        v = shifted_v + x[3:]
        return np.r_[p, v * np.sqrt(2 * MU / np.linalg.norm(p) / (1 + v @ v))]

    def residual(x):
        return ((propagate(np.array([unpack(x)]), days, obs)[0] - sky) * ARCSEC).ravel()

    trial = least_squares(residual, np.zeros(6), x_scale="jac", max_nfev=32)
    fit = unpack(trial.x)
    error = chord(model(fit, days, obs), sky)
    rms_source = np.sqrt(np.mean(error[: len(tr_t)] ** 2))
    rms_recovery = np.sqrt(np.mean(error[len(tr_t) :] ** 2))
    return dict(
        training_rms_arcsec=rms_source,
        return_rms_arcsec=rms_recovery,
        state=fit.tolist(),
        epoch_tdb_mjd=epoch,
        residual_arcsec=error.tolist(),
    )


def fields_on_days(family, days):
    from astropy import units as u
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time

    epoch = family["epoch"]
    states = np.asarray(family["states"])
    sight = np.mean(states[:, :3], axis=0)
    center_ra = np.rad2deg(np.arctan2(sight[1], sight[0])) % 360
    result = {}
    for dates in np.array_split(np.asarray(days), 1 + len(days) // 180):
        midnight = Time(np.r_[dates, dates[-1] + 1] + 0.5, format="mjd", scale="utc")
        obs = (
            (
                get_body_barycentric("earth", midnight)
                - get_body_barycentric("sun", midnight)
            )
            .xyz.to_value(u.au)
            .T
        )
        dt = midnight.tdb.mjd - epoch
        sky = propagate(states, dt, obs)
        ra = np.rad2deg(np.arctan2(sky[:, :, 1], sky[:, :, 0]))
        ra = (ra - center_ra + 180) % 360 - 180
        dec = np.rad2deg(np.arcsin(sky[:, :, 2]))
        east = np.diff(ra, axis=1) * np.cos(np.deg2rad(dec[:, :-1])) * 3600 / 24
        north = np.diff(dec, axis=1) * 3600 / 24
        for i, d in enumerate(dates):
            if abs(d + 0.5 - epoch) <= 44:
                continue
            a, b = ra[:, i], dec[:, i]
            ve, vn = east[:, i], north[:, i]
            # Margin absorbs variation between samples, sub-day motion and site position.
            result[int(d)] = (
                float(a.min() - 0.5),
                float(a.max() + 0.5),
                float(b.min() - 0.4),
                float(b.max() + 0.4),
                float(ve.min() - 2.4),
                float(ve.max() + 2.4),
                float(vn.min() - 2.4),
                float(vn.max() + 2.4),
            )
    return center_ra, result


def raw_forecast_cases(data, dates):
    windows = defaultdict(list)
    rate_windows = {}
    for key in TARGETS:
        center, fields = fields_on_days(data[key], dates)
        rate_windows[key] = {day: sky[4:] for day, sky in fields.items()}
        for day, sky in fields.items():
            stamp = date.fromordinal(day + SYSTEM_EPOCH).strftime("%Y %m %d")
            windows[stamp].append((key, day, center, *sky[:4]))
    return windows, rate_windows


def collect(windows):
    groups = {key: defaultdict(list) for key in TARGETS}
    counts = Counter()
    dates = {}
    with gzip.open(args.itf, "rt", encoding="ascii", errors="replace") as src:
        for line in src:
            counts["snapshot_rows"] += 1
            window = windows.get(line[15:25])
            if not window or line[14] not in "CB" or line[77:80] not in locations:
                continue
            try:
                t, ra, dec = read_row(line, dates)
            except ValueError:
                counts["unparseable"] += 1
                continue
            station = line[77:80]
            x, y = offset(station, int(t - 0.5))
            ra += x / (3600 * math.cos(math.radians(dec)))
            dec += y / 3600
            ident = line[:12].strip()
            if not ident:
                continue
            for key, _, center, alo, ahi, dlo, dhi in window:
                dra = (ra - center + 180) % 360 - 180
                if dlo <= dec <= dhi and alo <= dra <= ahi:
                    station = line[77:80]
                    groups[key][(station, night_index(station, t), ident)].append(
                        (t, ra, dec)
                    )
    return groups, counts


def build_groups(raw, epoch):
    rows = []
    for (site, night, ident), observations in raw.items():
        unique = sorted(set(map(tuple, observations)))
        t, ra, dec = np.asarray(unique).T
        if abs(t.mean() - epoch) <= 45:
            continue
        duration = np.ptp(t)
        rate = None
        if len(t) >= 2 and duration >= 10 / 1440:
            x = (t - t.mean()) * 24
            dra = (ra - ra[0] + 180) % 360 - 180
            offsets = np.c_[dra * np.cos(np.deg2rad(dec.mean())), dec - dec[0]] * 3600
            rate = (x @ offsets) / (x @ x)
        mid_ra = (ra[0] + np.mean((ra - ra[0] + 180) % 360 - 180)) % 360
        rows.append(
            dict(
                station=site,
                night=night,
                id=ident,
                t=float(t.mean()),
                radec=[float(mid_ra), float(dec.mean())],
                observations=unique,
                rate=rate,
                duration_hours=float(duration * 24),
            )
        )
    return sorted(rows, key=lambda r: r["t"])


def grid_triangles(family):
    labels = {
        (r, fraction): i
        for i, (_, r, fraction) in enumerate(family["astrometric_grid"])
    }
    triangles = []
    used = set()
    for (r, radial), i in labels.items():
        idx = np.flatnonzero(RADIAL == radial)[0]
        other = [labels.get((r + 0.5, radial))]
        if idx < len(RADIAL) - 1:
            step = RADIAL[idx + 1]
            other.extend([labels.get((r, step)), labels.get((r + 0.5, step))])
        members = [j for j in other if j is not None]
        if len(members) == 3:
            triangles.extend([[i, members[0], members[2]], [i, members[1], members[2]]])
        if len(members) in (1, 2):
            triangles.append([i, *members, *([i] * (2 - len(members)))])
        if members:
            used.update([i, *members])
    triangles.extend([[i, i, i] for i in set(labels.values()) - used])
    return np.asarray(triangles)


def near_mesh(features, triangles):
    """Closest points on projected triangles, including the three edges."""
    a, b, c = features[triangles].transpose(1, 0, 2)
    u, v = b - a, c - a
    inner = lambda x, y: np.sum(x * y, axis=1)
    uu, vv, uv = inner(u, u), inner(v, v), inner(u, v)
    au, av = inner(a, u), inner(a, v)
    det = uu * vv - uv**2
    aa = (uv * av - vv * au) / np.maximum(det, 1e-25)
    bb = (uv * au - uu * av) / np.maximum(det, 1e-25)
    w = c - b
    x = np.clip(-au / np.maximum(uu, 1e-25), 0, 1)
    y = np.clip(-av / np.maximum(vv, 1e-25), 0, 1)
    z = np.clip(-inner(b, w) / np.maximum(inner(w, w), 1e-25), 0, 1)
    zeros = np.zeros(len(a))
    weights = np.array(
        [
            np.column_stack([1 - aa - bb, aa, bb]),
            np.column_stack([1 - x, x, zeros]),
            np.column_stack([1 - y, zeros, y]),
            np.column_stack([zeros, 1 - z, z]),
        ]
    )
    offsets = np.linalg.norm(
        np.einsum("rni,inf->rnf", weights, np.array([a, b, c])), axis=-1
    )
    offsets[0, (aa < 0) | (bb < 0) | (aa + bb > 1) | (det <= 1e-25)] = np.inf
    best = np.argmin(offsets, axis=0)
    return np.min(offsets, axis=0), weights[best, np.arange(len(a))]


def identify_candidates(key, family, raw, control=False, rate_windows=None):
    rows = build_groups(raw, family["epoch"])
    if not rows:
        return dict(groups=0, candidates=[], nearest=[])
    states = np.asarray(family["states"])
    triangles = grid_triangles(family)
    epoch = family["epoch"]
    tr_geo = local_geometry(points(family["training"]))
    counts = Counter(groups=len(rows), rows=sum(len(r["observations"]) for r in rows))
    counts["unique_nights"] = len(set(r["night"] for r in rows))
    rated = [r for r in rows if r["rate"] is not None]
    counts["groups_with_observed_rate"] = len(rated)
    if rate_windows:

        def moving_within_daily_range(row):
            east, north = row["rate"]
            elo, ehi, nlo, nhi = rate_windows.get(
                int(row["t"]), (-np.inf, np.inf, -np.inf, np.inf)
            )
            return elo <= east <= ehi and nlo <= north <= nhi

        rated = [r for r in rated if moving_within_daily_range(r)]
    counts["rated_in_daily_range"] = len(rated)
    shortlist = []

    for first in range(0, len(rated), 150):
        sample = rated[first : first + 150]
        t, obs, vo, sky, basis = local_geometry(sample)
        dt = t - epoch
        forecast = propagate(states, dt, obs)
        err = chord(forecast, sky)

        velocities = propagate(states, dt + 0.015, obs + vo * 0.015) - forecast
        velocities = (
            np.einsum("sti,tki->stk", velocities, basis) * ARCSEC / (24 * 0.015)
        )
        for j, row in enumerate(sample):
            xy = ((forecast[:, j] - sky[j]) @ basis[j].T) * ARCSEC
            # Drop opposite-sky tangent projections and triangles far outside the local region.
            voxels = triangles[np.min(err[:, j][triangles], axis=1) < 45000]
            if not len(voxels):
                continue
            features = np.column_stack(
                (xy / 120, (velocities[:, j] - row["rate"]) / 0.65)
            )
            separation, weights = near_mesh(features, voxels)
            keep = np.flatnonzero(separation <= 3.0)
            if not len(keep):
                continue
            selected = keep[np.argsort(separation[keep])[:3]]
            seeds = np.einsum("ij,ijk->ik", weights[selected], states[voxels[selected]])
            counts["screened_after_rate"] += 1
            shortlist.append((row, seeds))
    print("screen", key, counts, flush=True)
    candidates = []
    for row, seeds in shortlist:
        geo = local_geometry(points([row]))
        fits = []
        for seed in seeds:
            fit = refine(seed, epoch, tr_geo, geo)
            fits.append(fit)
            if fit["training_rms_arcsec"] <= CUT and fit["return_rms_arcsec"] <= 1.0:
                break
        best = min(
            fits, key=lambda r: max(r["training_rms_arcsec"], r["return_rms_arcsec"])
        )
        candidates.append({**row, "rate": row["rate"].tolist(), **best})
    candidates.sort(key=lambda r: max(r["training_rms_arcsec"], r["return_rms_arcsec"]))
    good = [
        r
        for r in candidates
        if r["training_rms_arcsec"] <= CUT and r["return_rms_arcsec"] <= 1.0
    ]
    return dict(
        counts=counts,
        accepted=len(good),
        best=[
            dict(
                id=r["id"],
                station=r["station"],
                n=len(r["observations"]),
                start=r["training_rms_arcsec"],
                extra=r["return_rms_arcsec"],
            )
            for r in good[:1]
        ],
    )


@lru_cache(None)
def offset(site, night):
    key = f"{site}.{night}"
    if key in offsets:
        return offsets[key]
    # Extra station-nights without slow triples get independent deterministic draws.
    return (
        shifts(
            band,
            draw
            + 1000
            + night * 1000
            + int.from_bytes(site.encode(), "big") * 100000000,
            [key],
        )[0]
        if draw
        else (0.0, 0.0)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in ("itf", "tracks", "sites", "catalog", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("trial", type=int)
    args = parser.parse_args()
    args.local_night = True
    with args.itf.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == SHA
    locations = sites(args.sites)
    local_noon = {k: v.lon.deg / 360 - 0.5 for k, v in locations.items()}
    inventory = json.loads(args.tracks.read_text())
    assert inventory["sha256"] == SHA
    tracks = inventory["tracks"]
    keys = np.unique([f"{r['station']}.{r['night']}" for r in tracks])
    (case,) = [
        json.loads(l)
        for l in args.catalog.read_text().splitlines()
        if json.loads(l)["band"] * 256 + json.loads(l)["draw"] == args.trial
    ]
    band, draw = case["band"], case["draw"]
    offsets = dict(zip(keys, shifts(band, draw, keys)))
    profiles = {}
    data = {}
    for i, rec in enumerate(case["passed"]):
        training = []
        for index in rec["indices"]:
            tr = tracks[index]
            x, y = offset(tr["station"], tr["night"])
            a = np.rad2deg(
                np.array([x / np.cos(np.deg2rad(tr["radec"][1])), y]) / ARCSEC
            )
            training.append(
                dict(
                    tr,
                    radec=(tr["radec"] + a).tolist(),
                    observations=(tr["observations"] + np.r_[0, a]).tolist(),
                )
            )
        profiles[i] = profile(training, locations)
        epoch, states = fit_family(i, training)
        print("family", i, len(states), flush=True)
        assert states
        data[i] = dict(
            training=training,
            epoch=epoch,
            states=[s[-1].tolist() for s in states],
            astrometric_grid=[s[:3] for s in states],
        )
    TARGETS = list(data)
    windows, rates = raw_forecast_cases(data, range(55927, 61406))
    raw, snapshot = collect(windows)
    assert snapshot["snapshot_rows"] == 8952834
    result = []
    for key, family in data.items():
        result.append(
            dict(
                indices=case["passed"][key]["indices"],
                states=len(family["states"]),
                **identify_candidates(key, family, raw[key], rate_windows=rates[key]),
            )
        )
    args.output.write_text(
        json.dumps(dict(band=band, draw=draw, results=result), allow_nan=False) + "\n"
    )
