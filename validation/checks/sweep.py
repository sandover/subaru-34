"""Rescan the dated MPC isolated file, including both tails outside the original interval."""

import gzip, hashlib, json, sys
from collections import Counter
from datetime import date
from pathlib import Path
import numpy as np
from astropy.coordinates import angular_separation

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ephemeris import Ephemeris

source = Path(sys.argv[1])
groups = {"inside": [], "outside": []}
counts = Counter()
limit = 900
known = {"H495293", "H430117", "H495294", "H489648"}
epoch = date(1858, 11, 17)


def parse(r):
    if len(r) != 80 or r[44:45] not in (b"+", b"-"):
        raise ValueError
    t = (date(int(r[15:19]), int(r[20:22]), 1) - epoch).days + float(r[23:32]) - 1
    a = 15 * sum(float(x) / 60**i for i, x in enumerate(r[32:44].split()))
    b = sum(float(x) / 60**i for i, x in enumerate(r[45:56].split()))
    if not (0 <= a < 360 and 0 <= b <= 90 and r[32:44].strip() and r[45:56].strip()):
        raise ValueError
    return t, a, (-b if r[44:45] == b"-" else b)


def batches():
    batch = []
    with gzip.open(source) as stream:
        for raw in stream:
            counts["lines"] += 1
            r = raw.rstrip(b"\r\n")
            if r[14:15] in (b"s", b"v"):
                counts["observer_offset"] += 1
                continue
            try:
                t, a, b = parse(r)
            except ValueError:
                counts["parse_failure"] += 1
                continue
            if not 15020 < t < 62000:
                counts["outside_model"] += 1
                continue
            batch.append((r, t, a, b))
            if len(batch) >= 100000:
                yield batch
                batch = []
    if batch:
        yield batch


eph = Ephemeris(15019, 62001)
lo, hi = 62000, 0
for batch in batches():
    t, a, b = np.array([r[1:] for r in batch]).T
    lo, hi = min(lo, t.min()), max(hi, t.max())
    x, y = eph.predict_radec(t + 69.184 / 86400)
    d = 3600 * np.degrees(angular_separation(*np.radians([x, y, a, b])))
    assert np.isfinite(d).all()
    mask = (t >= 43850) & (t <= 61380)
    for label, use in [("inside", mask), ("outside", ~mask)]:
        counts[label] += int(use.sum())
        if not use.any():
            continue
        ids = np.flatnonzero(use)
        for i in ids[np.argsort(d[ids])[:25]]:
            groups[label].append(
                {
                    "separation_arcsec": round(float(d[i]), 4),
                    "record": batch[i][0].decode(),
                }
            )
        counts[label + "_within_60"] += int((use & (d < 60)).sum())
        counts[label + "_within_900"] += int((use & (d < limit)).sum())
for label, rows in groups.items():
    groups[label] = sorted(rows, key=lambda r: r["separation_arcsec"])[:25]
print(counts, lo, hi, flush=True)
for label, rows in groups.items():
    print(label, next((r for r in rows if r["record"][:12].strip() not in known), None))
with source.open("rb") as f:
    digest = hashlib.file_digest(f, "sha256").hexdigest()
Path("sweep.json").write_text(
    json.dumps(
        dict(sha256=digest, counts=counts, mjd=[lo, hi], closest=groups), indent=2
    )
    + "\n"
)
