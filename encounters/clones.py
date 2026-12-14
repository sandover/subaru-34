"""Check sensitivity to JPL's correlated element errors using a local Gaussian."""

import json, sys
from pathlib import Path
import numpy as np
import rebound
from jplephem.spk import SPK

K = SPK.open(sys.argv[1])
D = json.loads(Path("../dynamics/initial.json").read_text())
b = np.deg2rad(84381.448 / 3600)
c, s = np.cos(b), np.sin(b)
rng = np.random.default_rng(342051)


def check(name):
    orbit = json.loads(Path(name + ".json").read_text())["response"]["orbit"]
    cov = orbit["covariance"]
    if not cov:
        return {"status": "no covariance"}
    epoch = float(cov["epoch"])
    assert "elements" in cov or float(orbit["epoch"]) == epoch
    assert cov["labels"] == ["e", "q", "tp", "node", "peri", "i"]
    el = {r["name"]: float(r["value"]) for r in cov.get("elements", orbit["elements"])}
    p = np.array([el[k] for k in ["e", "q", "tp", "om", "w", "i"]])
    C = np.array(cov["data"], float)
    S = np.sqrt(C.diagonal())
    L = np.linalg.cholesky(C / np.outer(S, S))
    samples = p + (rng.normal(size=(256, 6)) @ L.T) * S
    ok = (samples[:, 0] >= 0) & (samples[:, 0] < 1) & (samples[:, 1] > 0)
    sim = rebound.Simulation()
    sim.G = D["mu"] * 365.25**2
    for (mass, _), body in zip(D["planets"], [10, 5, 6, 7, 8]):
        x, v = (
            np.array(K[0, body].compute_and_differentiate(epoch))
            @ np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
            / 149597870.7
        )
        sim.add(
            m=mass,
            x=x[0],
            y=x[1],
            z=x[2],
            vx=v[0] * 365.25,
            vy=v[1] * 365.25,
            vz=v[2] * 365.25,
        )
    sim.N_active = 5
    for e, q, tp, node, w, i in np.vstack((p, samples[ok])):
        a = q / (1 - e)
        sim.add(
            primary=sim.particles[0],
            a=a,
            e=e,
            inc=np.radians(i),
            Omega=np.radians(node),
            omega=np.radians(w),
            M=(epoch - tp) * np.sqrt(D["mu"] / a**3),
        )
    sim.integrator = "whfast"
    sim.dt = 0.05
    X = np.empty((sim.N, 3))
    years = 2027 + np.arange(2001) * 0.05
    distances = []
    for y in years:
        sim.integrate((2461406.5 - epoch) / 365.25 + y - 2027)
        sim.serialize_particle_data(xyz=X)
        distances.append(np.linalg.norm(X[5:] - X[4], axis=1))
    d = np.array(distances)

    def stats(x):
        return [round(float(v), 6) for v in [x[0], *np.percentile(x[1:], [5, 50, 95])]]

    return dict(
        accepted=int(ok.sum()),
        sigma_e=S[0],
        minimum_au=stats(d.min(axis=0)),
        year=stats(years[d.argmin(axis=0)]),
    )


results = {
    name: check(name)
    for name in ["2016QB135", "469442", "591376", "2025OS190", "2025OW736"]
}
Path("sensitivity.json").write_text(json.dumps(results, indent=2) + "\n")
