"""Do the original observations alone predict this planetary encounter?"""

import rebound
from scipy.optimize import least_squares

from initial import Path, V, json, np, o, planets, pv, rotate, state

rng = np.random.default_rng(3417)
out = {}
for label, idx in [
    ("Subaru", np.arange(7, 21)),
    ("Subaru_CFHT", np.arange(7, 25)),
    ("Subaru_2019", np.r_[2, 7:21]),
    ("Blanco", np.arange(7)),
    ("all", np.arange(21)),
    ("through2019", np.r_[0:3, 7:21]),
]:
    ids = (idx[:, None] * 2 + np.arange(2)).ravel()
    L = np.linalg.inv(np.linalg.cholesky(V[np.ix_(ids, ids)]))
    p = (state - o.seed) / o.scales
    fit = least_squares(
        lambda x: L @ o.residual(x)[ids],
        p,
        jac=lambda x: L @ o.jac(x)[ids],
        method="lm",
        xtol=1e-11,
    )
    assert fit.success
    z = o.seed + fit.x * o.scales
    energy_ratio = np.linalg.norm(z[3:]) / np.sqrt(2 * o.MU / np.linalg.norm(z[:3]))
    print(label, z, energy_ratio, flush=True)
    C = np.linalg.inv(fit.jac.T @ fit.jac)
    delta = rng.normal(size=(500, 6)) @ np.linalg.cholesky(C).T
    samples = fit.x + np.vstack([np.zeros(6), delta])
    sim = rebound.Simulation()
    sim.G = o.MU

    def add(m, y):
        sim.add(m=m, x=y[0], y=y[1], z=y[2], vx=y[3], vy=y[4], vz=y[5])

    for m, y in planets:
        add(m, y)
    sun = pv(10)
    for p in samples:
        add(0, rotate(o.seed + p * o.scales + sun))
    sim.N_active = 5
    sim.integrator = "whfast"
    sim.dt = 15
    coords = np.empty((sim.N, 3))
    dist = []
    for t in np.arange(0, 60 * 365, 30):
        sim.integrate(t)
        sim.serialize_particle_data(xyz=coords)
        dist.append(np.linalg.norm(coords[5:] - coords[4], axis=1))
    a = np.min(dist, axis=0)
    years = 2018.71 + np.argmin(dist, axis=0) * 30 / 365.25
    result = dict(
        speed_over_escape=energy_ratio,
        nominal_au=a[0],
        nominal_year=years[0],
        distance_percentiles=np.percentile(a[1:], [2.5, 50, 97.5]).tolist(),
        year_percentiles=np.percentile(years[1:], [2.5, 50, 97.5]).tolist(),
        weighted_rms=np.sqrt(np.mean(fit.fun**2)),
    )
    out[label] = result
    print(label, result, flush=True)
Path("stress.json").write_text(json.dumps(out, indent=2) + "\n")
