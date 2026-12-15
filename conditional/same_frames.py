"""Compare two common timestamps. Do not use measurements on other exposures."""

from pathlib import Path
from collections import defaultdict
import json, sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation/replay"))
from tracklets import read_row

here = Path(__file__).resolve().parent
p = json.loads((here / "precision.json").read_text())["3"]
groups = defaultdict(dict)
dates = {}
for line in open(sys.argv[1]):
    t, a, d = read_row(line, dates)
    assert t in [57638.36229, 57638.40325] and line[77:80] == "T09"
    groups[line[:12].strip()][t] = [a, d]
pairs = {
    k: np.array([row[t] for t in sorted(row)])
    for k, row in groups.items()
    if len(row) == 2
}
target = pairs["H489648"]
delta = np.array([p[f"H489648-{i}"]["offset"] for i in [13, 14]])
scale = np.array([np.cos(np.deg2rad(target[0, 1])), 1]) * 3600
pred = (target - target[0]) * scale + delta
out = []
for k, xy in pairs.items():
    offset = (xy - target[0]) * scale
    motion = np.diff(offset, axis=0)[0]
    diff = np.linalg.norm(motion - np.diff(pred, axis=0)[0])
    out.append(
        dict(
            id=k,
            motion=motion.tolist(),
            motion_error=float(diff),
            rms=float(np.sqrt(np.mean(np.sum((offset - pred) ** 2, axis=1)))),
        )
    )
out.sort(key=lambda x: x["motion_error"])
print(len(out), out[:3], sorted(out, key=lambda x: x["rms"])[:2])
(here / "same-frames.json").write_text(
    json.dumps(
        dict(
            count=len(out),
            prediction=np.diff(pred, axis=0)[0].tolist(),
            closest_motion=out[:5],
            closest_position=sorted(out, key=lambda x: x["rms"])[:5],
        ),
        indent=2,
    )
    + "\n"
)
