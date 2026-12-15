"""Recount conditional tests from saved draws and peak lists."""

import json, sys, gzip
from pathlib import Path
from collections import Counter
from scipy.stats import beta

here = Path(__file__).resolve().parent


def dump(name, obj):
    (here / name).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def limits(h, n):
    return dict(
        hits=h,
        trials=n,
        frequency=h / n,
        upper95=float(beta.ppf(0.95, h + 1, n - h)) if h < n else 1.0,
    )


def fourth():
    with gzip.open(here / "draws.jsonl.gz", "rt") as f:
        trials = [json.loads(l) for l in f]
    assert sorted((x["band"], x["index"]) for x in trials) == [
        (i, j) for i in range(2) for j in range(512)
    ]
    result = {}
    cut = 0.13623226032894292
    for b in [0, 1]:
        data = [x for x in trials if x["band"] == b]
        for scope in ["all", "34"]:
            for choice in ["best", "other"]:
                winners = []
                for row in data:
                    candidates = [
                        (c[choice]["score_arcsec"], k, c[choice]["id"], row["index"])
                        for k, c in row["cases"].items()
                        if c[choice] and scope in ("all", k)
                    ]
                    if candidates:
                        winners.append(min(candidates))
                hits = [a for a in winners if a[0] <= cut]
                result[f"{b}-{scope}-{choice}"] = dict(
                    **limits(len(hits), len(data)),
                    ids=dict(Counter(x[2] for x in hits)),
                    best=sorted(winners)[:5],
                    within_10_percent=sum(a[0] <= cut * 1.1 for a in winners),
                    within_25_percent=sum(a[0] <= cut * 1.25 for a in winners),
                )
    dump("fourth-summary.json", result)
    for label, v in result.items():
        print(label, v["hits"], v["ids"], v["best"][0])


def corridors():
    result = {}
    for m, step in [("09", 2374), ("11", 2370)]:
        rows = [
            json.loads(l)
            for l in (here / f"corridors-{m}.jsonl").read_text().splitlines()
        ]
        assert len(rows) == 121
        ref = next(p for p in rows[0]["peaks"] if p["step"] == step)
        selected = [
            i
            for i, r in enumerate(rows)
            if i and r["covered"] >= 0.9 * rows[0]["covered"]
        ]
        failures = [
            (i, p["step"], p["error"])
            for i, r in enumerate(rows)
            for p in r["peaks"]
            if "error" in p
        ]

        def passed(metric, clean=False):
            return [
                i
                for i in selected
                if any(
                    "error" not in p
                    and not p["saturated_exposures"]
                    and (not clean or not p["bright_fixed_core"])
                    and p[metric] >= ref[metric]
                    for p in rows[i]["peaks"]
                )
            ]

        result[m] = dict(
            comparable=selected,
            peak_count=sum(len(r["peaks"]) for r in rows),
            failures=failures,
            target=ref["score_new"],
            raw=passed("score"),
            difference=passed("score_new"),
            clean=passed("score_new", True),
            moffat=passed("score_moffat"),
        )
        print(
            m,
            len(selected),
            len(failures),
            {k: len(result[m][k]) for k in ["raw", "difference", "clean", "moffat"]},
        )
        if m == "09":
            positions = [x["shift"] for x in rows]
        else:
            assert positions == [x["shift"] for x in rows]
    result["joint"] = {
        q: sorted(set(result["09"][q]) & set(result["11"][q]))
        for q in ("comparable", "difference", "clean", "moffat")
    }
    print("joint", len(result["joint"]["comparable"]), result["joint"]["difference"])
    dump("corridor-summary.json", result)


if __name__ == "__main__":
    if "fourth" in sys.argv:
        fourth()
    if "corridors" in sys.argv:
        corridors()
