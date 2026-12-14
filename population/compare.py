"""Compare the published Subaru 34 fits to the full JPL TNO sample."""

import argparse
from collections import Counter
from datetime import datetime, timezone
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

from astropy import units as u
from astropy.coordinates import get_body_barycentric_posvel, solar_system_ephemeris
from astropy.time import Time
import numpy as np
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
FIELDS = (
    "spkid,pdes,full_name,epoch,equinox,a,e,q,i,om,w,ma,sigma_a,sigma_e,"
    "sigma_q,sigma_i,sigma_om,sigma_w,first_obs,last_obs,data_arc,n_obs_used,"
    "condition_code,source"
)
JPL_URL = "https://ssd-api.jpl.nasa.gov/sbdb_query.api?" + urlencode(
    {"sb-class": "TNO", "fields": FIELDS, "full-prec": "true", "sort": "spkid"}
)
OBLIQUITY = np.deg2rad(84381.448 / 3600)
COS, SIN = np.cos(OBLIQUITY), np.sin(OBLIQUITY)
ECLIPTIC = np.array([[1, 0, 0], [0, COS, SIN], [0, -SIN, COS]])
ELEMENTS = ("a", "e", "q", "i", "om", "w", "period_y", "aphelion")


def load_catalog(path):
    with gzip.open(path, "rt") as stream:
        catalog = json.load(stream)
    rows = [dict(zip(catalog["fields"], row)) for row in catalog["data"]]
    if len(rows) != catalog["count"] or len({row["spkid"] for row in rows}) != len(rows):
        raise ValueError("Incomplete catalogue or duplicate SPK IDs")
    if set(row["equinox"] for row in rows) != {"J2000"}:
        raise ValueError("Expected all catalogue orbits in the J2000 ecliptic")
    return rows


def number(rows, name):
    return np.array([float(row[name]) if row[name] is not None else np.nan for row in rows])


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def orbital_directions(i, om, w):
    """Unit angular momentum, perihelion and transverse vectors."""
    i, om, w = np.deg2rad([i, om, w])
    node = np.stack([np.cos(om), np.sin(om), np.zeros_like(om)], axis=-1)
    pole = np.stack([np.sin(i) * np.sin(om), -np.sin(i) * np.cos(om), np.cos(i)], axis=-1)
    perihelion = np.cos(w)[..., None] * node + np.sin(w)[..., None] * np.cross(pole, node)
    return pole, perihelion, np.cross(pole, perihelion)


def elements(r, v, mu):
    radius = np.linalg.norm(r, axis=-1)
    pole = unit(np.cross(r, v))
    node = np.cross([0, 0, 1], pole)
    eccentricity = np.cross(v, np.cross(r, v)) / mu - unit(r)
    a = 1 / (2 / radius - np.sum(v**2, axis=-1) / mu)
    e = np.linalg.norm(eccentricity, axis=-1)
    i = np.rad2deg(np.arctan2(np.linalg.norm(pole[..., :2], axis=-1), pole[..., 2]))
    om = np.rad2deg(np.arctan2(node[..., 1], node[..., 0])) % 360
    w = np.rad2deg(np.arctan2(
        np.sum(np.cross(node, eccentricity) * pole, axis=-1),
        np.sum(node * eccentricity, axis=-1),
    )) % 360
    period = 2 * np.pi * np.sqrt(np.where(a > 0, a, np.nan) ** 3 / mu) / 365.25
    return dict(zip(ELEMENTS, (a, e, a * (1 - e), i, om, w, period, a * (1 + e))))


def catalog_vectors(el, mean_anomaly, mu):
    """Convert elliptic heliocentric elements to vectors at their own epochs."""
    a, e = el["a"], el["e"]
    mean = np.deg2rad(mean_anomaly) % (2 * np.pi)
    anomaly = np.where(e < 0.8, mean, np.pi)
    for _ in range(50):
        step = (anomaly - e * np.sin(anomaly) - mean) / (1 - e * np.cos(anomaly))
        anomaly -= step
        if np.max(np.abs(step)) < 1e-12:
            break
    else:
        raise ValueError("Kepler solver did not converge")
    _, p, t = orbital_directions(el["i"], el["om"], el["w"])
    minor = np.sqrt(1 - e**2)
    rate = np.sqrt(mu / a**3) / (1 - e * np.cos(anomaly))
    r = (a * (np.cos(anomaly) - e))[..., None] * p + (a * minor * np.sin(anomaly))[..., None] * t
    v = (-a * rate * np.sin(anomaly))[..., None] * p + (a * rate * minor * np.cos(anomaly))[..., None] * t
    return r, v


def sun_vectors(epochs, ephemeris):
    unique, inverse = np.unique(epochs, return_inverse=True)
    with solar_system_ephemeris.set(ephemeris):
        r, v = get_body_barycentric_posvel("sun", Time(unique, format="jd", scale="tdb"))
    return r.xyz.to_value(u.au).T[inverse] @ ECLIPTIC.T, v.xyz.to_value(u.au / u.day).T[inverse] @ ECLIPTIC.T


def load_model(path):
    spec = importlib.util.spec_from_file_location("subaru_original_orbit", path)
    model = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model)
    return model


def refit_sensitivity(model, reference):
    """Vary night weighting and delete one UTC site-night at a time."""
    records = model.records[:21]
    nights = [f"{row['site']} {row['utc'][:10]}" for row in records]
    count = Counter(nights)
    nominal = np.repeat([float(row["sigma_arcsec"]) for row in records], 2)
    grouped = nominal * np.repeat([np.sqrt(count[night]) for night in nights], 2)
    p0 = (reference - model.seed) / model.scales
    fits = {}
    for key, weights, keep in [
        ("published_weights", nominal, np.ones(len(nominal), dtype=bool)),
        ("grouped_weights", grouped, np.ones(len(nominal), dtype=bool)),
        *[
            (f"drop {night}", grouped, np.repeat([n != night for n in nights], 2))
            for night in sorted(count)
        ],
    ]:
        fit = least_squares(
            lambda x: model.residual(x)[: len(weights)][keep] / weights[keep],
            p0,
            jac=lambda x: model.jac(x)[: len(weights)][keep] / weights[keep, None],
            method="lm",
            xtol=1e-10,
        )
        if not fit.success:
            raise ValueError(f"Fit failed for {key}")
        state = model.seed + fit.x * model.scales
        covariance = np.linalg.inv(fit.jac.T @ fit.jac)
        covariance *= model.scales[:, None] * model.scales[None, :]
        r, v = state.reshape(2, 3) @ ECLIPTIC.T
        el = elements(r, v, model.MU)
        samples = np.random.default_rng(34).multivariate_normal(state, covariance, size=4096)
        sr, sv = np.moveaxis(samples.reshape(-1, 2, 3) @ ECLIPTIC.T, 1, 0)
        sample_el = elements(sr, sv, model.MU)
        fits[key] = {
            "heliocentric": el,
            "assumed_independent_error_sigma": {k: np.std(sample_el[k]) for k in ELEMENTS},
            "chi2": np.sum(fit.fun**2),
            "degrees_of_freedom": len(fit.fun) - len(fit.x),
            "state": state.tolist(),
        }
    return fits


def advance(model, state, epoch, comparison_jd, ephemeris):
    """Propagate the Subaru orbit over the 2018–2026 gap with the DE440s planets."""
    from scipy.integrate import solve_ivp
    from scipy.interpolate import CubicSpline
    from astropy.coordinates import get_body_barycentric

    dt = comparison_jd - epoch
    grid = np.arange(-1, dt + 2, 1.0)
    times = Time(epoch + grid, format="jd", scale="tdb")
    with solar_system_ephemeris.set(ephemeris):
        sun = get_body_barycentric("sun", times)
        planets = CubicSpline(grid, np.stack([
            (get_body_barycentric(p, times) - sun).xyz.to_value(u.au).T
            for p in model.gm
        ], axis=1))

    def derivative(t, y):
        r = y[:3]
        planet = planets(t)
        acceleration = model.masses @ (
            model.inverse_square(planet - r) - model.inverse_square(planet)
        )
        return np.r_[y[3:], acceleration - model.MU * model.inverse_square(r)]

    path = solve_ivp(derivative, (0, dt), state, method="DOP853", rtol=1e-12, atol=1e-14)
    if not path.success:
        raise ValueError(path.message)
    return path.y[:, -1]


def compare(rows, el, candidate, mask):
    """Describe a catalogue slice and locate peers under stated distance scales."""
    a, e, q, i = (el[k] for k in ("a", "e", "q", "i"))
    a0, e0, q0, i0 = (candidate[k] for k in ("a", "e", "q", "i"))
    size = np.log(np.where(a > 0, a, np.nan) / a0) / np.log(1.1)
    shape = np.sqrt(size**2 + ((e - e0) / 0.05)**2 + ((i - i0) / 5)**2)
    perihelion = np.sqrt(size**2 + ((q - q0) / 2)**2 + ((i - i0) / 5)**2)
    poles, perihelia, _ = orbital_directions(i, el["om"], el["w"])
    pole0, perihelion0, _ = orbital_directions(i0, candidate["om"], candidate["w"])
    pole_angle = np.rad2deg(np.arccos(np.clip(poles @ pole0, -1, 1)))
    apsis_angle = np.rad2deg(np.arccos(np.clip(perihelia @ perihelion0, -1, 1)))
    oriented = np.sqrt(size**2 + ((e - e0) / 0.05)**2 + (pole_angle / 5)**2 + (apsis_angle / 20)**2)

    def peers(metric):
        best = np.flatnonzero(mask)
        best = best[np.argsort(metric[best], kind="stable")[:10]]
        return [
            {
                **{k: rows[idx][k] for k in (
                    "spkid", "pdes", "full_name", "epoch", "first_obs", "last_obs",
                    "data_arc", "sigma_a", "sigma_e", "sigma_q", "sigma_i", "condition_code", "source",
                )},
                **{k: float(el[k][idx]) for k in ("a", "e", "q", "i", "om", "w")},
                "pole_separation_deg": float(pole_angle[idx]),
                "perihelion_direction_separation_deg": float(apsis_angle[idx]),
                "distance": float(metric[idx]),
            }
            for idx in best
        ]

    regional = (a >= 55) & (a <= 62)
    near_neptune = (q >= 29) & (q <= 33)
    windows = {
        "a_55_to_62": regional,
        "a_55_to_62_and_q_29_to_33": regional & near_neptune,
        "a_55_to_62_and_i_below_8": regional & (i < 8),
        "a_55_to_62_and_q_29_to_33_and_i_below_8": regional & near_neptune & (i < 8),
        "centered_da_2_dq_1_di_2": (abs(a - a0) <= 2) & (abs(q - q0) <= 1) & (abs(i - i0) <= 2),
        "centered_da_5_dq_2_di_5": (abs(a - a0) <= 5) & (abs(q - q0) <= 2) & (abs(i - i0) <= 5),
        "shape_distance_le_1": shape <= 1,
        "shape_distance_le_2": shape <= 2,
    }
    close = mask & windows["centered_da_2_dq_1_di_2"]
    return {
        "n": int(np.count_nonzero(mask)),
        "fraction_below_candidate": {
            k: np.count_nonzero(mask & (el[k] < candidate[k])) / np.count_nonzero(mask)
            for k in ("a", "e", "q", "i")
        },
        "counts": {k: int(np.count_nonzero(mask & window)) for k, window in windows.items()},
        "close_designations": [row["full_name"].strip() for row, keep in zip(rows, close) if keep],
        "a_e_i_neighbors": peers(shape),
        "a_q_i_neighbors": peers(perihelion),
        "oriented_neighbors": peers(oriented),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", type=Path, default=HERE.parent)
    parser.add_argument("--ephemeris", required=True, help="Local NASA/JPL DE440s SPK file")
    parser.add_argument("--refresh", action="store_true")
    args = parser.parse_args()
    catalog_path = HERE / "jpl-sbdb-tno.json.gz"
    if args.refresh:
        with urlopen(JPL_URL, timeout=90) as request:
            body = request.read()
        catalog_path.write_bytes(gzip.compress(body, mtime=0))
        (HERE / "jpl-sbdb-retrieval.json").write_text(json.dumps({
            "url": JPL_URL, "retrieved_utc": datetime.now(timezone.utc).isoformat(),
        }, indent=2) + "\n")
    source = args.package / "results/orbit.json"
    fits = json.loads(source.read_text())
    model = load_model(args.package / "orbit.py")
    rows = load_catalog(catalog_path)
    epochs = number(rows, "epoch")
    common_epoch, _ = Counter(epochs).most_common(1)[0]
    heliocentric = {k: number(rows, k) for k in ("a", "e", "q", "i", "om", "w")}
    mean_anomaly = number(rows, "ma")
    has_phase = np.isfinite(mean_anomaly)
    r, v = catalog_vectors(heliocentric, np.where(has_phase, mean_anomaly, 0), model.MU)
    check = elements(r, v, model.MU)
    for k in ("a", "e", "i"):
        if not np.allclose(heliocentric[k], check[k], atol=1e-8):
            raise ValueError(f"Catalogue Cartesian round-trip failed for {k}")
    sun_r, sun_v = sun_vectors(epochs, args.ephemeris)
    mu_barycentric = model.MU + np.sum(model.masses)
    barycentric = elements(r + sun_r, v + sun_v, mu_barycentric)
    results = {
        "catalogue_count": len(rows),
        "catalogue_sha256_uncompressed": hashlib.sha256(gzip.decompress(catalog_path.read_bytes())).hexdigest(),
        "orbit_json_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "common_epoch_jd_tdb": common_epoch,
        "catalogue_epoch_range_jd_tdb": [np.min(epochs), np.max(epochs)],
        "catalogue_missing_sigma_a": int(np.count_nonzero(np.isnan(number(rows, "sigma_a")))),
        "catalogue_missing_data_arc": int(np.count_nonzero(np.isnan(number(rows, "data_arc")))),
        "catalogue_source_counts": dict(Counter(row["source"] for row in rows)),
        "catalogue_missing_mean_anomaly": [row["full_name"].strip() for row, keep in zip(rows, has_phase) if not keep],
        "barycentric_bound_after_frame_change": int(np.count_nonzero(has_phase & (barycentric["a"] > 0))),
        "candidate_fits_at_2018_epoch": {},
    }
    for key, fit in fits.items():
        jd = fit["epoch_mjd_tdb"] + 2400000.5
        state = np.array(fit["state_au_au_per_day"])
        fr, fv = state.reshape(2, 3) @ ECLIPTIC.T
        sr, sv = sun_vectors(np.array([jd]), args.ephemeris)
        results["candidate_fits_at_2018_epoch"][key] = {
            "epoch_jd_tdb": jd,
            "heliocentric": elements(fr, fv, model.MU),
            "barycentric": elements(fr + sr[0], fv + sv[0], mu_barycentric),
        }
    nominal_fit = fits["first_21"]
    epoch = nominal_fit["epoch_mjd_tdb"] + 2400000.5
    state = np.array(nominal_fit["state_au_au_per_day"])
    results["by_night_fits"] = refit_sensitivity(model, state)
    common_state = advance(model, state, epoch, common_epoch, args.ephemeris)
    fr, fv = common_state.reshape(2, 3) @ ECLIPTIC.T
    sr, sv = sun_vectors(np.array([common_epoch]), args.ephemeris)
    candidate_common_helio = elements(fr, fv, model.MU)
    candidate_common_bary = elements(fr + sr[0], fv + sv[0], mu_barycentric)
    results["candidate_first_21_at_common_epoch"] = {
        "heliocentric": candidate_common_helio,
        "barycentric": candidate_common_bary,
    }
    precise = (
        (number(rows, "data_arc") >= 730)
        & (number(rows, "sigma_a") <= 0.3)
        & (number(rows, "sigma_e") <= 0.01)
        & (number(rows, "sigma_q") <= 0.3)
        & (number(rows, "sigma_i") <= 0.2)
    )
    common = epochs == common_epoch
    bound = has_phase & (barycentric["a"] > 0)
    results["catalogue_comparisons"] = {
        "full_heliocentric_native_epochs": compare(
            rows, heliocentric, candidate_common_helio, np.ones(len(rows), dtype=bool)
        ),
        "precise_heliocentric_native_epochs": compare(rows, heliocentric, candidate_common_helio, precise),
        "full_barycentric_native_epochs": compare(
            rows, barycentric, candidate_common_bary, bound
        ),
        "precise_barycentric_native_epochs": compare(
            rows, barycentric, candidate_common_bary, precise & bound
        ),
        "common_epoch_heliocentric": compare(rows, heliocentric, candidate_common_helio, common),
        "common_epoch_barycentric": compare(
            rows, barycentric, candidate_common_bary, common & bound
        ),
    }
    (HERE / "results.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
