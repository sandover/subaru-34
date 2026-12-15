#!/usr/bin/env python3
"""N-body orbit fitting for the Subaru 34 false-positive test.

Reuses the repo's own orbit.py machinery verbatim -- geometry(),
sites(), integrator(), the residual definition, the finite-difference
Jacobian and the Levenberg-Marquardt least_squares settings
(method='lm', xtol=1e-10) -- with all weights 0.20 arcsec (orbit.py's
Subaru weight).

The one structural adaptation is fit_fixed_rhodot. A free six-parameter
fit of a Subaru-only tracklet set slides to the unbound optimum even
for the real linkage (e = 1.58, largest residual 0.191 arcsec; the
bound ~42 au solution is a separate nearby minimum that the original
search reached by testing trial distances, METHODS.md). So the bound
family is fitted the same way the search found it: the topocentric
line-of-sight velocity is held at a scanned value while the
attributable (alpha, delta, alpha_dot, delta_dot at the epoch
observation) and the distance are fitted. Success is judged on the
fitted state alone: converged, bound (orbital energy < 0), distance in
[35, 50] au, largest residual at or below the envelope.
"""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).parent.parent))
import orbit  # noqa: E402

SITES = orbit.sites(orbit.DATA / 'sites.txt')
SCALES = np.array([1.0, 1.0, 1.0, 0.001, 0.001, 0.001])
SIGMA = 0.20  # arcsec, orbit.py's Subaru weight
DIST_BAND = (35.0, 50.0)


def elements_from_state(state):
    r, v = state[:3], state[3:]
    mu = orbit.MU
    rn = np.linalg.norm(r)
    energy = 0.5 * v @ v - mu / rn
    h = np.cross(r, v)
    e_vec = np.cross(v, h) / mu - r / rn
    e = float(np.linalg.norm(e_vec))
    a = float(-mu / (2 * energy)) if energy < 0 else float('inf')
    return a, e, float(energy)


class TrialFit:
    """orbit.py's n-body machinery for one trial set of rows."""

    def __init__(self, rows):
        self.rows = rows
        t, obs, obs_v, sky, basis = orbit.geometry(rows, SITES)
        self.t, self.obs, self.obs_v = t, obs, obs_v
        self.sky, self.basis = sky, basis
        self.epoch = t[1]
        self.dt = t - self.epoch
        self.project = orbit.integrator(self.epoch, self.dt, obs, 1.0)
        self.weights = np.repeat(SIGMA, 2 * len(rows))

    def _residual_factory(self, base):
        project, basis, sky = self.project, self.basis, self.sky

        def residual(p):
            rays = project(base + p * SCALES)
            return orbit.ARCSEC * np.einsum(
                'ijk,ik->ij', basis, rays - sky).ravel()

        def jac(p):
            step = 2e-6
            return np.stack(
                [(residual(p + e) - residual(p - e)) / (2 * step)
                 for e in np.eye(6) * step], axis=1)

        return residual, jac

    def run_lm(self, base):
        """Free six-parameter fit from the given base state (orbit.py's
        own fit, generalized to any starting state)."""
        residual, jac = self._residual_factory(base)
        w = self.weights
        sol = least_squares(lambda x: residual(x) / w, np.zeros(6),
                            jac=lambda x: jac(x) / w[:, None],
                            method='lm', xtol=1e-10)
        state = base + sol.x * SCALES
        delta = residual(sol.x).reshape(-1, 2)
        sep = np.linalg.norm(delta, axis=1)
        a, e, energy = elements_from_state(state)
        return dict(converged=bool(sol.success), state=state,
                    distance=float(np.linalg.norm(state[:3])),
                    max_resid=float(sep.max()),
                    rms=float(np.sqrt((sep ** 2).mean())),
                    a=a, e=e, bound=bool(energy < 0))

    def fit_fixed_rhodot(self, p_init, rho_dot):
        """N-body fit with the topocentric line-of-sight velocity held
        fixed (the scan variable), fitting the attributable + distance
        p = (dalpha, ddelta [arcsec], alphadot, deltadot [arcsec/day],
        rho [au]) with orbit.py's integrator, weights and LM settings.
        p_init uses the same parameterization as fp_screen's fits."""
        i0 = 1
        obs_i, obs_v_i = self.obs[i0], self.obs_v[i0]
        u0 = self.sky[i0]
        east, north = self.basis[i0]
        project, basis, sky = self.project, self.basis, self.sky

        def state_from(p):
            da, dd = np.radians(p[0] / 3600), np.radians(p[1] / 3600)
            u = u0 + da * east + dd * north
            u /= np.linalg.norm(u)
            adot = (np.radians(p[2] / 3600) * east +
                    np.radians(p[3] / 3600) * north)
            r = obs_i + p[4] * u
            v = obs_v_i + rho_dot * u + p[4] * adot
            return np.concatenate([r, v])

        def residual_p(p):
            rays = project(state_from(p))
            return orbit.ARCSEC * np.einsum(
                'ijk,ik->ij', basis, rays - sky).ravel()

        def jac_p(p):
            step = np.array([0.01, 0.01, 0.01, 0.01, 0.001])
            cols = []
            for k in range(5):
                dp = np.zeros(5)
                dp[k] = step[k]
                cols.append((residual_p(p + dp) - residual_p(p - dp)) /
                            (2 * step[k]))
            return np.stack(cols, axis=1)

        w = self.weights
        sol = least_squares(lambda p: residual_p(p) / w, np.asarray(p_init),
                            jac=lambda p: jac_p(p) / w[:, None],
                            method='lm', xtol=1e-10)
        state = state_from(sol.x)
        sep = np.linalg.norm(residual_p(sol.x).reshape(-1, 2), axis=1)
        a, e, energy = elements_from_state(state)
        return dict(converged=bool(sol.success), state=state,
                    distance=float(np.linalg.norm(state[:3])),
                    max_resid=float(sep.max()),
                    rms=float(np.sqrt((sep ** 2).mean())),
                    a=a, e=e, bound=bool(energy < 0),
                    rho_dot=rho_dot, params=sol.x.tolist())
