"""Refit the four arcs without fetching detector files."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path
import numpy as np
import orbit

for line in Path("SHA256SUMS").read_text().splitlines():
    digest, name = line.split("  ", 1)
    if hashlib.sha256(Path(name).read_bytes()).hexdigest() != digest:
        raise ValueError(f"Changed input: {name}")

reference = json.loads(Path("results/orbit.json").read_text())
for n in (3, 5, 7, 21):
    actual = orbit.fit(n)
    expected = reference[f"first_{n}"]
    for key in ("max_subaru_arcsec", "max_cfht_arcsec", "distance_au"):
        np.testing.assert_allclose(actual[key], expected[key], atol=0.001, rtol=0)
    print(
        n,
        "positions, maximum Subaru and CFHT errors (arcsec)",
        round(actual["max_subaru_arcsec"], 3),
        round(actual["max_cfht_arcsec"], 3),
        flush=True,
    )

from check_tables import check as check_exports
check_exports()

subprocess.run([sys.executable, "validation/replay/check.py"], check=True)
subprocess.run([sys.executable, "validation/check_dynamics.py"], check=True)
