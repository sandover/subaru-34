"""Reconstruct accepted draws, including the night when a label repeats."""

import json
import sys
from pathlib import Path

import numpy as np
from fp_mc import REAL_DESIGS, Pool

pool = Pool(Path(sys.argv[1]))
eligible = np.flatnonzero(pool.per_anchor)
weights = pool.per_anchor[eligible] / pool.per_anchor.sum()
rows = [json.loads(l) for l in Path("fp_uniform.jsonl").read_text().splitlines()]
keys = set()
for index, row in enumerate(rows):
    if index % 60 == 0:
        rng = np.random.default_rng(3412150 + index // 60)
    assert (row["seed"], row["trial"]) == (3412150 + index // 60, index % 60)
    while True:
        i = int(rng.choice(eligible, p=weights))
        a, b, c = pool.slot_candidates(i)
        j, k, m = [int(rng.choice(x)) for x in (a, b, c)]
        group = [i, j, k, m]
        nights = pool.night[group].tolist()
        if len(set(nights)) != 4:
            continue
        if nights[1] > nights[2] and k in a and j in b:
            continue
        names = pool.desig[group].tolist()
        if sorted(names) != sorted(REAL_DESIGS):
            break
    assert names == row["tracklets"] and row["n_pos"] == sum(pool.n[group])
    assert row.get("nights", nights) == nights
    row["nights"] = nights
    keys.add(tuple(sorted(group)))
assert len(rows) == len(keys) == 600
print("Verified 600 distinct four-night sets")
if "--export" in sys.argv:
    Path("fp_uniform.jsonl").write_text("".join(json.dumps(r) + "\n" for r in rows))
