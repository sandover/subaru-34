"""Geocentric ephemeris for the Subaru 34 candidate, built from the
published first_21 state vector in ../results/orbit.json, using the same
force model as ../orbit.py (Sun + 8 planets + Moon, astropy builtin
ephemeris, heliocentric integration with the Sun's acceleration removed).

The state is integrated once over a wide MJD range and splined; Earth
positions are splined on the same grid. Predictions are geocentric
(observatory topocentric parallax at ~42 au is <= ~0.21 arcsec, far below
sweep tolerances) with one light-time iteration.
"""

import json
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

iers.conf.auto_download = False

MU = 0.0002959122082855911
LIGHT_SPEED = 173.14463267  # au/day
HERE = Path(__file__).parent

# JPL DE440 GM ratios, same table as orbit.py
_GM = dict(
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
_MASSES = MU * np.array(list(_GM.values())) / 132712440041.279419


def _inv_sq(r):
    return r / np.linalg.norm(r, axis=-1, keepdims=True) ** 3


class Ephemeris:
    def __init__(self, mjd_lo=43800.0, mjd_hi=61400.0, planet_step=2.0,
                 sample_step=5.0):
        res = json.loads((HERE.parent / "results" / "orbit.json").read_text())
        fit = res["first_21"]
        self.epoch = float(fit["epoch_mjd_tdb"])
        self.state0 = np.array(fit["state_au_au_per_day"], dtype=float)

        grid = np.arange(mjd_lo - self.epoch, mjd_hi - self.epoch + planet_step,
                         planet_step)
        times = Time(self.epoch + grid, format="mjd", scale="tdb")
        sun = get_body_barycentric("sun", times)
        planet_pos = np.stack(
            [(get_body_barycentric(p, times) - sun).xyz.to_value("au").T
             for p in _GM],
            axis=1,
        )  # (nt, nbody, 3)
        self._planets = CubicSpline(grid, planet_pos, axis=0)
        earth = planet_pos[:, list(_GM).index("earth"), :]
        sample_dt = np.arange(mjd_lo - self.epoch,
                              mjd_hi - self.epoch + sample_step, sample_step)
        self._earth = CubicSpline(sample_dt, self._interp_planets(sample_dt)[
            :, list(_GM).index("earth"), :])
        self._obj = self._integrate(sample_dt)
        self._sample_dt = sample_dt

    def _interp_planets(self, dt):
        return self._planets(dt)

    def _derivative(self, t, state):
        r = state[:3]
        p = self._planets(t)  # (nbody, 3)
        force = _MASSES @ (_inv_sq(p - r) - _inv_sq(p))
        return np.concatenate((state[3:], force - MU * _inv_sq(r)))

    def _integrate(self, sample_dt):
        # Integrate backward from epoch to the earliest sample, then forward.
        pos = np.empty((len(sample_dt), 3))
        i0 = int(np.argmin(np.abs(sample_dt)))
        # sample_dt is increasing and contains values near 0; integrate in two
        # legs from the epoch state.
        def leg(t0, t1, st):
            sol = solve_ivp(self._derivative, (t0, t1), st, method="DOP853",
                            rtol=1e-12, atol=1e-14, dense_output=True)
            assert sol.success, sol.message
            return sol.sol
        back = leg(0.0, sample_dt[0], self.state0)
        fwd = leg(0.0, sample_dt[-1], self.state0)
        for i, dt in enumerate(sample_dt):
            sol = back if dt < 0 else fwd
            pos[i] = sol(dt)[:3]
        return CubicSpline(sample_dt, pos)

    def obj_pos(self, mjd_tdb):
        """Heliocentric position (au) at MJD TDB (scalar or array)."""
        return self._obj(np.asarray(mjd_tdb, dtype=float) - self.epoch)

    def earth_pos(self, mjd_tdb):
        return self._earth(np.asarray(mjd_tdb, dtype=float) - self.epoch)

    def predict_radec(self, mjd_tdb):
        """Geocentric RA/Dec (deg) at MJD TDB, light-time corrected."""
        t = np.asarray(mjd_tdb, dtype=float)
        scalar = t.ndim == 0
        t = np.atleast_1d(t)
        earth = self.earth_pos(t)
        emit = t.copy()
        for _ in range(3):
            rel = self.obj_pos(emit) - earth
            dist = np.linalg.norm(rel, axis=-1)
            emit = t - dist / LIGHT_SPEED
        rel = self.obj_pos(emit) - earth
        dist = np.linalg.norm(rel, axis=-1, keepdims=True)
        unit = rel / dist
        ra = np.degrees(np.arctan2(unit[..., 1], unit[..., 0])) % 360.0
        dec = np.degrees(np.arcsin(unit[..., 2]))
        if scalar:
            return float(ra[0]), float(dec[0])
        return ra, dec


if __name__ == "__main__":
    import csv
    eph = Ephemeris()
    rows = list(csv.DictReader((HERE.parent / "data" / "positions.csv").open()))
    res = json.loads((HERE.parent / "results" / "orbit.json").read_text())
    offs = res["first_21"]["predicted_minus_observed_east_north_arcsec"]
    print(f"{'id':12s} {'geocentric sep (arcsec)':>24s} {'published topo sep':>20s}")
    worst = 0.0
    for r in rows:
        # UTC -> TDB offset ~ +69.184 s; spline ephemeris is in TDB.
        mjd_tdb = float(r["mjd_utc"]) + 69.184 / 86400.0
        ra, dec = eph.predict_radec(mjd_tdb)
        dra = (ra - float(r["ra_deg"])) * np.cos(np.radians(float(r["dec_deg"])))
        ddec = dec - float(r["dec_deg"])
        sep_geo = 3600.0 * np.hypot(dra, ddec)
        e, n = offs[r["id"]]
        sep_pub = float(np.hypot(e, n))
        worst = max(worst, abs(sep_geo - sep_pub))
        print(f"{r['id']:12s} {sep_geo:24.3f} {sep_pub:20.3f}")
    print(f"\nmax |geocentric - published topocentric| separation difference: "
          f"{worst:.3f} arcsec (expected <= ~0.25 from topocentric parallax)")
