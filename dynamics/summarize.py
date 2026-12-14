"""Save trajectory diagnostics, without the large integration work files."""

import json
import sys
from pathlib import Path

import numpy as np

out = {}
for path in sys.argv[1:]:
    d = np.load(path)
    a, e, i, l, w, N, D = d["track"].T
    t = abs(d["time"])
    assert len(t) >= 20001 and np.all(np.isfinite(a))
    drift = np.abs(a - a[:, :1]) > 1.5
    times = {
        name: (float(t[row.argmax()]) if row.any() else None)
        for name, row in zip(d["names"], drift)
    }
    tests = {}
    for p, q in [(8, 3), (11, 4), (19, 7), (30, 11), (5, 2)]:
        angle = np.unwrap(p * l - q * N - (p - q) * w)
        tests[f"{p}:{q}"] = {
            int(k): int(sum(np.ptp(angle[:, t <= k], axis=1) < 2 * np.pi))
            for k in [10000, 50000, 100000, 500000, 2000000]
        }
    out[Path(path).stem] = dict(
        years=d["time"][-1],
        relative_energy_error=float(d["energy_error"]),
        first_departure_years=times,
        phase_span_under_one_turn=tests,
    )
Path("diagnostics.json").write_text(json.dumps(out, indent=2) + "\n")
