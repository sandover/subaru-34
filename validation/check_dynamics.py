"""Compare the pilot's two-body propagation to independent direct integration."""
import sys

import numpy as np
from scipy.integrate import solve_ivp

import fp_screen


def derivative(_, state):
    r = state[:3]
    return np.r_[state[3:], -fp_screen.MU * r / np.linalg.norm(r) ** 3]


def check():
    # At 42 au these are below and above escape speed respectively.
    for speed in (0.002, 0.006):
        state = np.array([42., 0., 0., .0001, speed, 0.])
        for t in (-420., 420.):
            direct = solve_ivp(derivative, (0, t), state, method="DOP853",
                               rtol=1e-13, atol=1e-15)
            assert direct.success
            actual = fp_screen.kepler_propagate(state, np.array([t]))[0]
            np.testing.assert_allclose(actual, direct.y[:3, -1], rtol=0, atol=1e-10)


if __name__ == "__main__":
    check()
    if len(sys.argv) > 1:
        fp_screen.use_native(sys.argv[1])
        check()
    print("Bound and unbound propagation agree with direct integration")
