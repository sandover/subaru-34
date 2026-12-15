#!/usr/bin/env python3
"""Stage A screen: fast two-body (Kepler) bound-orbit search.

Why this exists: the repo's n-body fitter (orbit.py) takes ~30 s per
start, and unconstrained least_squares slides to the unbound optimum
(e = 1.58) even for the real linkage. The original search (METHODS.md)
tested trial distances; the bound solution is found by scanning the one
poorly determined quantity, the line-of-sight velocity rho_dot.

This screen scans rho_dot, the TOPOCENTRIC line-of-sight velocity (the
quantity the attributable construction fixes). Its plausible range is
dominated by the observer's own motion: for the real linkage the true
value is -0.0159 au/day, of which only -0.0013 is the object's
heliocentric radial velocity. The grid is therefore centered per trial
at rho_dot0 = -(observer velocity . sightline), the value that makes
the heliocentric velocity perpendicular to the sightline, with offsets
+-0.0035 au/day in 0.001 steps -- sampling much of the bound heliocentric
radial-velocity range at 35-50 au (escape speed 0.0034-0.0041 au/day).
At each grid value it fits the remaining five quantities --
attributable (alpha, delta, alpha_dot, delta_dot at the epoch
observation) and the distance rho -- by the same weighted
Levenberg-Marquardt least_squares (method='lm', xtol=1e-10,
sigma = 0.20 arcsec) but with a Kepler two-body propagator instead of
orbit.py's n-body integrator. Observer geometry comes from orbit.py's
own geometry(). The screen only PROMOTES a trial: final success is
judged solely by the repo's n-body fitter (fp_fit.TrialFit) at its own
settings. The promotion threshold is validated on the real linkage
before any random trial is run (see fp_mc.py --calibrate).
"""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).parent.parent))
import orbit  # noqa: E402
import fp_fit  # noqa: E402

MU = orbit.MU
C = orbit.LIGHT_SPEED
RHO_DOT_OFFSETS = (-0.0035, -0.0025, -0.0015, -0.0005,
                   0.0005, 0.0015, 0.0025, 0.0035)
PROMOTE_ARCSEC = 2.0


def _stumpff(z):
    """Stumpff functions S(z), C(z), vectorized over z."""
    s = np.empty_like(z)
    c = np.empty_like(z)
    pos = z > 1e-6
    neg = z < -1e-6
    mid = ~(pos | neg)
    if pos.any():
        w = np.sqrt(z[pos])
        s[pos] = (w - np.sin(w)) / w ** 3
        c[pos] = (1 - np.cos(w)) / z[pos]
    if neg.any():
        w = np.sqrt(-z[neg])
        s[neg] = (np.sinh(w) - w) / ((-z[neg]) * w)
        c[neg] = (1 - np.cosh(w)) / z[neg]
    if mid.any():
        zm = z[mid]
        s[mid] = 1 / 6 - zm / 120 + zm * zm / 5040
        c[mid] = 0.5 - zm / 24 + zm * zm / 720
    return s, c


def kepler_propagate(state, dt):
    """Two-body propagation of a heliocentric state (au, au/day) by dt
    days (array). Returns positions (len(dt), 3). Universal variables,
    Newton iteration vectorized over all times at once."""
    r0, v0 = state[:3], state[3:]
    rn = np.linalg.norm(r0)
    sig0 = (r0 @ v0) / np.sqrt(MU)  # scalar coefficient in the chi equation
    alpha = 2.0 / rn - (v0 @ v0) / MU  # 1/a; >0 bound
    sq = np.sqrt(MU)
    t = np.asarray(dt, dtype=float)
    if alpha > 1e-9:
        chi = sq * abs(alpha) * t
    else:
        chi = sq * t / rn
    for _ in range(50):
        s, c = _stumpff(alpha * chi * chi)
        f = sig0 * chi * chi * c + (1 - alpha * rn) * chi ** 3 * s \
            + rn * chi - sq * t
        dchi = sig0 * chi * (1 - alpha * chi * chi * s) \
            + (1 - alpha * rn) * chi * chi * c + rn
        step = f / dchi
        chi = chi - step
        if np.max(np.abs(step)) < 1e-13:
            break
    s, c = _stumpff(alpha * chi * chi)
    F = 1 - chi * chi * c / rn
    G = t - chi ** 3 * s / sq
    return F[:, None] * r0 + G[:, None] * v0


def use_native(path):
    """Enable the optional C++ implementation after testing both conic signs."""
    global kepler_propagate
    import ctypes as ct
    native = ct.CDLL(str(path)).propagate
    arr = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    native.argtypes = [arr, arr, ct.c_int, arr]
    native.restype = None

    def fast(state, dt):
        out = np.empty((len(dt), 3))
        native(np.ascontiguousarray(state, float), np.ascontiguousarray(dt, float), len(dt), out)
        return out

    for speed in (.002, .006):
        state = np.array([42., 0., 0., .0001, speed, 0.])
        dt = np.array([-420., 0., 7., 420.])
        np.testing.assert_allclose(fast(state, dt), kepler_propagate(state, dt),
                                   rtol=0, atol=1e-11)
    kepler_propagate = fast


class ScreenFit:
    """Two-body rho_dot-scan fit for one trial set of rows."""

    def __init__(self, rows):
        self.rows = rows
        t, obs, obs_v, sky, basis = orbit.geometry(rows, fp_fit.SITES)
        self.t, self.obs, self.obs_v = t, obs, obs_v
        self.sky, self.basis = sky, basis
        self.epoch = t[1]
        self.dt = t - self.epoch
        self.i0 = 1

    def _state(self, p, rho_dot):
        """p = (dalpha_arcsec, ddelta_arcsec, alphadot_arcsec/day,
        deltadot_arcsec/day, rho_au) relative to the epoch sightline."""
        i0 = self.i0
        u0 = self.sky[i0]
        east, north = self.basis[i0]
        da, dd = np.radians(p[0] / 3600), np.radians(p[1] / 3600)
        u = u0 + da * east + dd * north
        u /= np.linalg.norm(u)
        rho = p[4]
        adot = np.radians(p[2] / 3600) * east + np.radians(p[3] / 3600) * north
        r = self.obs[i0] + rho * u
        v = self.obs_v[i0] + rho_dot * u + rho * adot
        return np.concatenate([r, v])

    def _residuals(self, p, rho_dot):
        state = self._state(p, rho_dot)
        emission = self.dt.copy()
        pos = None
        for _ in range(3):
            pos = kepler_propagate(state, emission)
            ray = pos - self.obs
            length = np.linalg.norm(ray, axis=1, keepdims=True)
            emission = self.dt - length[:, 0] / C
        rays = ray / length
        return orbit.ARCSEC * np.einsum(
            'ijk,ik->ij', self.basis, rays - self.sky).ravel()

    def fit(self, first_tracklet_rows):
        """Scan rho_dot; return (best_bound_in_band, all_results).
        best is the bound, in-band fit with the smallest max_resid,
        or None."""
        i0 = self.i0
        # initial attributable rate from the first tracklet (arcsec/day)
        tt = self.t[first_tracklet_rows] - self.t[i0]
        rates = []
        for k in range(2):
            comp = self.basis[i0][k]
            offs = [np.einsum('j,j', comp, self.sky[j] - self.sky[i0])
                    for j in first_tracklet_rows]
            rates.append(np.degrees(np.polyfit(tt, offs, 1)[0]) * 3600)
        p0 = np.array([0.0, 0.0, rates[0], rates[1], 42.0])
        w = np.repeat(fp_fit.SIGMA, 2 * len(self.rows))
        center = -float(self.obs_v[i0] @ self.sky[i0])
        results = []
        best = None
        for rho_dot in [center + o for o in RHO_DOT_OFFSETS]:
            try:
                sol = least_squares(
                    lambda p: self._residuals(p, rho_dot) / w, p0,
                    method='lm', xtol=1e-10)
                state = self._state(sol.x, rho_dot)
                sep = np.linalg.norm(
                    self._residuals(sol.x, rho_dot).reshape(-1, 2), axis=1)
                a, e, energy = fp_fit.elements_from_state(state)
                rec = dict(rho_dot=rho_dot, converged=bool(sol.success),
                           state=state, params=sol.x, distance=float(
                               np.linalg.norm(state[:3])),
                           max_resid=float(sep.max()),
                           rms=float(np.sqrt((sep ** 2).mean())),
                           a=a, e=e, bound=bool(energy < 0))
            except Exception as exc:
                rec = dict(rho_dot=rho_dot, converged=False,
                           reason=f'{type(exc).__name__}: {exc}',
                           max_resid=None, bound=False, distance=None)
            results.append(rec)
            if (rec.get('bound') and rec.get('distance') and
                    fp_fit.DIST_BAND[0] <= rec['distance'] <=
                    fp_fit.DIST_BAND[1]):
                if best is None or rec['max_resid'] < best['max_resid']:
                    best = rec
        return best, results
