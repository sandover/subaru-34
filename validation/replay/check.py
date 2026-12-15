"""Audit published counts and recompute the per-catalog bounds offline."""

import json
from pathlib import Path
from statistics import median

from scipy.stats import beta

here = Path(__file__).resolve().parent


def read(name):
    return [json.loads(line) for line in (here / name).read_text().splitlines()]


old = read("../fp_mc_pilot.jsonl") + read("../fp_mc_results.jsonl")
fresh = read("../fp_uniform.jsonl")
for rows, expected in [(old, 22), (fresh, 41)]:
    assert len(rows) == 600 and all(
        "error" not in r and not r["promoted"] and not r["success"] for r in rows
    )
    residuals = [r["screen_best"]["max_resid"] for r in rows if r["screen_best"]]
    assert len(residuals) == expected
    print(
        "in-band screens, min, median, max",
        len(residuals),
        min(residuals),
        median(residuals),
        max(residuals),
    )
assert len({tuple(sorted(zip(r["tracklets"], r["nights"]))) for r in fresh}) == 600
assert all(len(set(r["nights"])) == 4 for r in fresh)
assert json.loads((here.parent / "fp_calibration.json").read_text())["success"]
(observed,) = read("observed.json")
assert observed["counts"] == [605938, 32836917, 1028, 46459, 1860615]
assert (
    observed["triples"],
    observed["cross"],
    observed["joint"],
    len(observed["passed"]),
) == (128, 55, 15, 4)
catalogs = read("catalogs.jsonl")
assert [(r["band"], r["draw"]) for r in catalogs] == [
    (b, i) for b in range(2) for i in range(1, 257)
]


def key(r):
    return r["band"], r["draw"]


returns = read("returns.jsonl")
assert [key(r) for r in returns] == [
    key(r) for r in [observed] + catalogs if r["passed"]
]
by_key = {key(r): r["results"] for r in returns}
for r in [observed] + catalogs:
    fits = by_key.get(key(r), [])
    assert [q["indices"] for q in fits] == [q["indices"] for q in r["passed"]]
    assert all(q["joint"] <= 1 and q["middle"] <= 0.75 for q in r["passed"])
    assert all(bool(q["accepted"]) == bool(q["best"]) for q in fits)
baseline = by_key[0, 0]
assert [r["accepted"] for r in baseline] == [27, 13, 2, 3]


def score(q):
    return max(q["start"], q["extra"])


target = baseline[1]["best"][0]
assert target["id"] == "H489648" and abs(score(target) - 0.13623226032894292) < 1e-10
for band in range(2):
    rows = [r for r in catalogs if r["band"] == band]
    hits = [r for r in rows if r["passed"]]
    scores = [
        min((score(q) for f in by_key[key(r)] for q in f["best"]), default=float("inf"))
        for r in hits
    ]
    counts = (
        len(hits),
        sum(s < float("inf") for s in scores),
        sum(s <= score(target) for s in scores),
    )
    assert counts == [(3, 2, 0), (0, 0, 0)][band]
    print(
        "band",
        band,
        "totals",
        *[sum(r[k] for r in rows) for k in ("triples", "cross", "joint")],
    )
    print("best scores", scores)
    for n in counts:
        print(n, "of", len(rows), "upper 95%", beta.ppf(0.95, n + 1, len(rows) - n))
