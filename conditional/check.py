"""Run from any directory to check the saved experiment without archive access."""

from pathlib import Path
import gzip, json
import numpy as np

here = Path(__file__).resolve().parent


def read(name):
    return json.loads((here / name).read_text())


def lines(name):
    return [json.loads(l) for l in (here / name).read_text().splitlines()]


def verify_images():
    trial = read("holdout.json")
    assert not any(
        x.startswith(("C", "H489648", "D4", "D5", "D6", "D7"))
        for x in trial["training"]
    )
    assert len(trial["training"]) == 15
    assert trial["ranked"][0]["id"] == "H489648"
    for i in range(4):
        f = read(f"fit-{i}.json")
        assert not set([i, 3, 4, 5, 6, 19, 20, 21, 22, 23, 24]).intersection(
            f["training"]
        )
        assert set(f["init"]).issubset(f["training"])
        assert max(f["miss"][19:21]) < 0.55
    np.testing.assert_allclose(
        read("fit-3.json")["miss"][19:21], trial["ranked"][0]["errors"], atol=0.00001
    )
    with np.load(here / "centering.npz") as c:
        rms = np.sqrt(np.sum(c["errors"] ** 2, axis=2).mean(axis=1))
        assert len(rms) == 941 and sum(rms[1:] <= rms[0]) == 8
        assert not (c["strengths"][1:] >= c["strengths"][0]).all(axis=1).any()
        assert abs(rms[0] - read("centering.json")["nonlinear_rms"]) < 0.00001
    assert read("pixel-all.json")["shared_0"]["none"]["hits"] == 26
    for mode, n in [("all", 88), ("available", 940), ("selected", 786)]:
        q = read(f"pixel-{mode}.json")["correlated"]["none"]
        assert q["hits"] == 0 and q["controls"] == n
    assert read("held-scores.json")["available"]["matches"] == 710
    e = read("ellipse.json")
    assert e["mean"]["matches"] == 147 and e["mean"]["controls"] == 717
    np.testing.assert_allclose(
        e["exact"]["scores"],
        read("held-scores.json")["selected"]["scores"],
        atol=1e-6,
        rtol=0,
    )
    a, b = lines("corridors-09.jsonl"), lines("corridors-11.jsonl")
    assert len(a) == len(b) == 121 and len({tuple(r["shift"]) for r in a}) == 121
    assert all(x["shift"] == y["shift"] for x, y in zip(a, b))
    s = read("corridor-summary.json")
    assert len(s["joint"]["comparable"]) == 111 and len(s["joint"]["difference"]) == 6
    expected = {(0, 2374, 2370)}
    for i in s["joint"]["difference"]:
        for u in a[i]["peaks"]:
            for v in b[i]["peaks"]:
                if (
                    not (u["saturated_exposures"] or v["saturated_exposures"])
                    and u["score_new"] >= s["09"]["target"]
                    and v["score_new"] >= s["11"]["target"]
                ):
                    expected.add((i, u["step"], v["step"]))
    pairs = [read(p.name) for p in here.glob("pair-*.json")]
    assert len(expected) == 9 and expected == {
        (p["index"], p["sep"], p["nov"]) for p in pairs
    }
    assert all(
        p["fit_success"] and p["within_frozen_cut"] == (p["index"] == 0) for p in pairs
    )
    print(
        "Verified both holdout fits, shifted images and all qualifying two-month pairs"
    )


def verify_draws():
    with gzip.open(here / "draws.jsonl.gz", "rt") as src:
        draws = [json.loads(l) for l in src]
    assert sorted((r["band"], r["index"]) for r in draws) == [
        (i, j) for i in range(2) for j in range(512)
    ]
    summary = read("fourth-summary.json")
    for band in (0, 1):
        for which in ("best", "other"):
            for fam in ("all", "34"):
                hits = 0
                for r in draws:
                    if r["band"] != band:
                        continue
                    assert set(r["cases"]) == {"31", "34", "44", "64"}
                    match = False
                    for family, c in r["cases"].items():
                        p = c[which]
                        if not p or fam not in ("all", family):
                            continue
                        assert which == "best" or p["id"] != "H489648"
                        assert p["score_arcsec"] == max(
                            p["training_rms_arcsec"], p["return_rms_arcsec"]
                        )
                        match |= p["score_arcsec"] <= 0.13623226032894292
                    hits += int(match)
                assert summary[f"{band}-{fam}-{which}"]["hits"] == hits
    print("Verified 1024 unique trial indices and eight conditional counts")


if __name__ == "__main__":
    verify_images()
    verify_draws()
