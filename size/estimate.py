"""Estimate the red absolute magnitude and the diameter at fixed albedo."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
PHOTOMETRY = HERE / "photometry.json"
MU_SUN = 0.0002959122082855911  # AU^3/day^2
LIGHT_AU_PER_DAY = 173.144632674240
AU_KM = u.au.to(u.km)
SUN_DECAM_R = -26.96
SUN_PS1_R = -26.93
SUN_HSC_R2 = -26.93
SUN_SIGMA_MAG = 0.02
PHASE_SLOPE = 0.10
CALIBRATION_MAG = 0.03
ALBEDOS = (0.04, 0.05, 0.08, 0.10, 0.15, 0.20, 0.25)
MAG_PER_FRAC_FLUX = 2.5 / np.log(10)


def load(path):
    return json.loads(path.read_text())


def geometry(utc, orbit):
    """Distances and phase angle at the retarded position, using solar gravity."""
    times = Time(utc, scale="utc")
    reception = times.tdb.mjd - orbit["epoch_mjd_tdb"]
    earth = (get_body_barycentric("earth", times)
             - get_body_barycentric("sun", times)).xyz.to_value(u.au).T
    state = orbit["state_au_au_per_day"]

    def derivative(_, y):
        position = y[:3]
        return np.r_[y[3:], -MU_SUN * position / np.linalg.norm(position)**3]

    backward = solve_ivp(derivative, (0, min(reception.min(), 0) - 1), state,
                         dense_output=True, method="DOP853", rtol=1e-12, atol=1e-14)
    forward = solve_ivp(derivative, (0, max(reception.max(), 0) + 1), state,
                        dense_output=True, method="DOP853", rtol=1e-12, atol=1e-14)
    if not (backward.success and forward.success):
        raise RuntimeError("Orbit integration failed")

    emission = reception
    for _ in range(4):
        position = np.where(emission < 0, backward.sol(emission), forward.sol(emission))[:3].T
        ray = position - earth
        delta = np.linalg.norm(ray, axis=1)
        emission = reception - delta / LIGHT_AU_PER_DAY

    r = np.linalg.norm(position, axis=1)
    phase = np.degrees(np.arctan2(np.linalg.norm(np.cross(position, ray), axis=1),
                                 np.sum(position * ray, axis=1)))
    return [
        dict(heliocentric_au=ri, geocentric_au=di, phase_deg=angle,
             distance_term_mag=5 * np.log10(ri * di))
        for ri, di, angle in zip(r, delta, phase)
    ]


def diameter_times_sqrt_albedo(h, sun):
    return 2 * AU_KM * 10**((sun - h) / 5)


def apparent_to_absolute(row, slope):
    return row["apparent_mag"] - row["distance_term_mag"] - slope * row["phase_deg"]


def combine_decam(rows, slope=PHASE_SLOPE, extra_nightly_mag=0.0):
    correction = 10**(0.4 * np.array([
        row["distance_term_mag"] + slope * row["phase_deg"] for row in rows
    ]))
    flux = np.array([row["apparent_flux_nanomaggy"] for row in rows]) * correction
    noise = np.array([row["apparent_error_nanomaggy"] for row in rows]) * correction
    noise = np.hypot(noise, flux * extra_nightly_mag / MAG_PER_FRAC_FLUX)
    weights = 1 / noise**2
    mean = np.average(flux, weights=weights)
    std = weights.sum()**-0.5
    h = 22.5 - 2.5 * np.log10(mean)
    # A Gaussian flux interval maps to asymmetric intervals in magnitude and diameter.
    h_bright, h_faint = 22.5 - 2.5 * np.log10([mean + std, mean - std])
    return dict(
        h_decam_r=h,
        h_photometric_1sigma=[h_bright, h_faint],
        chi_square_constant_brightness=np.sum(((flux - mean) / noise)**2),
        diameter_times_sqrt_albedo_km=diameter_times_sqrt_albedo(h, SUN_DECAM_R),
    )


def decam_rows(center="forecast"):
    rows = []
    for exposure in load(PHOTOMETRY)["blanco"]:
        fit = exposure[center]
        flux = fit["flux_nanomaggy"]
        error = np.hypot(fit["pixel_noise_nanomaggy"], flux * CALIBRATION_MAG / MAG_PER_FRAC_FLUX)
        rows.append(dict(
            exposure=exposure["exposure"], utc=exposure["utc"],
            apparent_mag=fit["magnitude"], approximate_mag_error=MAG_PER_FRAC_FLUX * error / flux,
            apparent_flux_nanomaggy=flux, apparent_error_nanomaggy=error,
        ))
    return rows


def cfht_measurement():
    red = load(PHOTOMETRY)["cfht"]
    local_controls = red["control_flux25"]
    control_noise = 1.4826 * np.median(np.abs(local_controls - np.median(local_controls)))
    flux = red["flux25"]
    utc = Time(red["midpoints"], scale="utc").mean().isot
    return dict(
        utc=utc, frames=red["frame_names"], apparent_mag=25 - 2.5 * np.log10(flux),
        approximate_mag_error_from_local_controls=MAG_PER_FRAC_FLUX * control_noise / flux,
        flux25=flux, control_flux25_robust_scatter=control_noise, control_count=len(local_controls),
    )


def subaru_rows(repo):
    observations = [row["obs80"] for row in load(repo / "data/subaru.json")]
    with (repo / "data/positions.csv").open() as stream:
        positions = [row for row in csv.DictReader(stream) if row["site"] == "T09"]
    rows = []
    for obs, position in zip(observations, positions, strict=True):
        if position["id"].split("-")[0] != obs[5:12]:
            raise ValueError("Subaru photometry and position IDs differ")
        if obs[70] == "r":
            rows.append(dict(id=position["id"], utc=position["utc"], apparent_mag=float(obs[65:70])))
    return rows


def add_geometry(rows, orbit):
    return [
        dict(row, **distances)
        for row, distances in zip(rows, geometry([row["utc"] for row in rows], orbit), strict=True)
    ]


def add_red_brightness(row, sun):
    h = apparent_to_absolute(row, PHASE_SLOPE)
    return dict(
        row, h_native_red=h, solar_apparent_mag=sun,
        h_decam_r_equivalent_at_equal_red_albedo=h + SUN_DECAM_R - sun,
        diameter_times_sqrt_albedo_km=diameter_times_sqrt_albedo(h, sun),
    )


def estimate(repo):
    orbits = load(repo / "results/orbit.json")
    orbit = orbits["first_21"]
    decam = add_geometry(decam_rows(), orbit)
    cfht = add_red_brightness(add_geometry([cfht_measurement()], orbit)[0], SUN_PS1_R)
    subaru = [
        add_red_brightness(row, SUN_PS1_R if row["utc"][:4] == "2015" else SUN_HSC_R2)
        for row in add_geometry(subaru_rows(repo), orbit)
    ]
    combined = combine_decam(decam)
    h = combined["h_decam_r"]
    h_bright, h_faint = combined["h_photometric_1sigma"]
    bright = np.hypot(h - h_bright, SUN_SIGMA_MAG)
    faint = np.hypot(h_faint - h, SUN_SIGMA_MAG)
    size = combined["diameter_times_sqrt_albedo_km"]
    slope_checks = {str(slope): combine_decam(decam, slope) for slope in (0, 0.20)}
    orbit_checks = {
        name: combine_decam(add_geometry(decam_rows(), branch))["h_decam_r"]
        for name, branch in orbits.items()
    }
    return dict(
        phase_slope_mag_per_degree=PHASE_SLOPE, solar_decam_r_apparent_mag=SUN_DECAM_R,
        assumed_solar_mag_sigma=SUN_SIGMA_MAG, adopted_decam_nightly_zeropoint_mag=CALIBRATION_MAG,
        decam_r=[add_red_brightness(row, SUN_DECAM_R) for row in decam],
        combined_decam_r=combined,
        diameters=[
            dict(geometric_albedo=p, diameter_km=size / np.sqrt(p),
                 diameter_1sigma_photometry_and_sun_km=[
                     diameter_times_sqrt_albedo(h + faint, SUN_DECAM_R) / np.sqrt(p),
                     diameter_times_sqrt_albedo(h - bright, SUN_DECAM_R) / np.sqrt(p),
                 ])
            for p in ALBEDOS
        ],
        sensitivity=dict(
            phase_slope=slope_checks, h_decam_r_by_orbit_fit=orbit_checks,
            center_fit=combine_decam(add_geometry(decam_rows("fitted"), orbit)),
            extra_independent_0p20_mag_scatter_per_night=combine_decam(decam, extra_nightly_mag=0.20),
        ),
        cfht_red_tentative=cfht, subaru_red_catalog=subaru,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--subaru-repo", type=Path, default=HERE.parent)
    args = parser.parse_args()
    result = estimate(args.subaru_repo)
    (HERE / "results.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
