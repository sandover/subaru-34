"""Test the Subaru 34 linkage from the published positions."""

import csv
import json
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import (
    EarthLocation,
    get_body_barycentric,
    get_body_barycentric_posvel,
)
from astropy.time import Time
from astropy.utils import iers
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

iers.conf.auto_download = False
MU = 0.0002959122082855911
LIGHT_SPEED = 173.14463267
ARCSEC = 206264.806247
DATA = Path(__file__).parent / "data"


def sites(file):
    coords = {}
    for line in file.read_text().splitlines():
        try:
            lon, cos_phi, sin_phi = map(float, (line[4:13], line[13:21], line[21:30]))
        except ValueError:
            continue
        lon = np.deg2rad(lon)
        coords[line[:3]] = EarthLocation.from_geocentric(
            *(
                6378.137
                * np.array([cos_phi * np.cos(lon), cos_phi * np.sin(lon), sin_phi])
            ),
            unit=u.km,
        )
    return coords


def geometry(tracks, locations):
    times = Time([tr["t"] for tr in tracks], format="mjd", scale="utc")
    earth, earth_v = get_body_barycentric_posvel("earth", times)
    sun, sun_v = get_body_barycentric_posvel("sun", times)
    observer = (earth - sun).xyz.to_value(u.au).T.copy()
    observer_v = (earth_v - sun_v).xyz.to_value(u.au / u.day).T.copy()
    stations = np.array([t["station"] for t in tracks])
    for station in np.unique(stations):
        select = stations == station
        offset, velocity = locations[station].get_gcrs_posvel(times[select])
        observer[select] += offset.xyz.to_value(u.au).T
        observer_v[select] += velocity.xyz.to_value(u.au / u.day).T
    ra, dec = np.deg2rad(np.asarray([t["radec"] for t in tracks]).T)
    direction = np.c_[np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)]
    east = np.c_[-np.sin(ra), np.cos(ra), np.zeros(len(ra))]
    north = np.c_[-np.cos(ra) * np.sin(dec), -np.sin(ra) * np.sin(dec), np.cos(dec)]
    pole = np.stack([east, north], axis=1)
    return times.tdb.mjd, observer, observer_v, direction, pole


# JPL DE440 GM ratios, https://ssd.jpl.nasa.gov/astro_par.html
gm = dict(
    mercury=22031.868551,
    venus=324858.592,
    earth=398600.435507,
    moon=4902.800118,
    mars=42828.375816,
    jupiter=126712764.10,
    saturn=37940584.8418,
    uranus=5794556.4,
    neptune=6836527.10058,
)
masses = MU * np.array(list(gm.values())) / 132712440041.279419


def inverse_square(r):
    return r / np.linalg.norm(r, axis=-1, keepdims=True) ** 3


def integrator(epoch, dt, observer, step):
    start_day = min(-1, int(np.floor(min(dt))) - 1)
    grid = np.arange(start_day - 1, max(dt) + 2, step)
    times = Time(epoch + grid, format="mjd", scale="tdb")
    sun = get_body_barycentric("sun", times)
    planets = CubicSpline(
        grid,
        np.stack(
            [(get_body_barycentric(p, times) - sun).xyz.to_value("au").T for p in gm],
            axis=1,
        ),
    )

    def derivative(t, state):
        r = state[:3]
        p = planets(t)
        # Heliocentric coordinates require subtracting the Sun's acceleration.
        force = masses @ (inverse_square(p - r) - inverse_square(p))
        return np.concatenate((state[3:], force - MU * inverse_square(r)))

    def predict(state):
        def solve(x, y, initial):
            s = solve_ivp(
                derivative,
                (x, y),
                initial,
                method="DOP853",
                rtol=1e-12,
                atol=1e-14,
                dense_output=True,
            )
            assert s.success
            return s

        start = solve(0, start_day, state).y[:, -1]
        path = solve(start_day, dt.max() + 1, start).sol
        emission = dt
        for _ in range(4):
            ray = path(emission)[:3].T - observer
            length = np.linalg.norm(ray, axis=1, keepdims=True)
            emission = dt - length[:, 0] / LIGHT_SPEED
        return ray / length

    return predict


with (DATA / "positions.csv").open() as stream:
    records = list(csv.DictReader(stream))
rows = [
    dict(
        t=float(r["mjd_utc"]),
        station=r["site"],
        radec=[float(r["ra_deg"]), float(r["dec_deg"])],
    )
    for r in records
]
t, obs, _, sky, basis = geometry(rows, sites(DATA / "sites.txt"))
epoch = t[1]
dt = t - epoch
project = integrator(epoch, dt, obs, 1.0)
# For each sightline make the two perpendicular components of r+vt-observer vanish.
A = np.concatenate([basis[:3], basis[:3] * dt[:3, None, None]], axis=2).reshape(6, 6)
rhs = np.einsum("ijk,ik->ij", basis[:3], obs[:3]).ravel()
seed = np.linalg.solve(A, rhs)

scales = np.array([1.0, 1.0, 1.0, 0.001, 0.001, 0.001])


def residual(p):
    rays = project(seed + p * scales)
    return ARCSEC * np.einsum("ijk,ik->ij", basis, rays - sky).ravel()


def jac(p):
    step = 2e-6
    return np.stack(
        [(residual(p + e) - residual(p - e)) / (2 * step) for e in np.eye(6) * step],
        axis=1,
    )


def fit(n):
    weights = np.repeat([float(r["sigma_arcsec"]) for r in records[:n]], 2)
    solution = least_squares(
        lambda x: residual(x)[: 2 * n] / weights,
        np.zeros(6),
        jac=lambda x: jac(x)[: 2 * n] / weights[:, None],
        method="lm",
        xtol=1e-10,
    )
    if not solution.success:
        raise RuntimeError(solution.message)
    state = seed + solution.x * scales
    delta = residual(solution.x).reshape(-1, 2)
    separation = np.linalg.norm(delta, axis=1)
    return dict(
        epoch_mjd_tdb=epoch,
        state_au_au_per_day=state.tolist(),
        distance_au=np.linalg.norm(state[:3]),
        max_subaru_arcsec=max(separation[7:21]),
        max_cfht_arcsec=max(separation[21:]),
        predicted_minus_observed_east_north_arcsec={
            r["id"]: d.round(5).tolist() for r, d in zip(records, delta)
        },
    )


if __name__ == "__main__":
    print(json.dumps({f"first_{n}": fit(n) for n in (3, 5, 7, 21)}, indent=2))
