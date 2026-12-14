"""Extend the measurement search to short and unspecified JPL observing spans."""

import gzip, json, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen

catalog = json.load(gzip.open("../../population/jpl-sbdb-tno.json.gz"))
rows = [dict(zip(catalog["fields"], r)) for r in catalog["data"]]
targets = {
    r["pdes"]: ("unknown" if r["data_arc"] is None else "short")
    for r in rows
    if r["data_arc"] is None or float(r["data_arc"]) <= 30
}
controls = json.load(gzip.open("observations.json.gz"))
base = {
    r["readable"]: controls["responses"][r["packed"]]["payload"][0]["OBS80"]
    for r in controls["sample"]
}
base.update(json.loads(Path("subaru-months.json").read_text()))
archive = Path("additional.json.gz")


def fetch(name):
    req = Request(
        "https://data.minorplanetcenter.net/api/get-obs",
        data=json.dumps(dict(desigs=[name], output_format=["OBS80"])).encode(),
        method="GET",
        headers={"Content-Type": "application/json"},
    )
    try:
        with urlopen(req, timeout=25) as resp:
            lines = json.load(resp)[0]["OBS80"]
        if lines and lines.strip():
            return name, lines
    except Exception as err:
        print(name, str(err), flush=True)
    return name, None


if "--fetch" in sys.argv:
    saved = json.load(gzip.open(archive)) if archive.exists() else {}
    todo = sorted(
        targets.keys() - base.keys() - saved.keys(), key=lambda k: (targets[k], k)
    )
    print("missing", len(todo), flush=True)

    def save():
        archive.write_bytes(
            gzip.compress(json.dumps(saved, sort_keys=True).encode(), mtime=0)
        )

    with ThreadPoolExecutor(max_workers=6) as pool:
        for i, (name, lines) in enumerate(pool.map(fetch, todo), 1):
            if lines:
                saved[name] = lines
            if i % 100 == 0:
                print(i, len(saved), flush=True)
                save()
    save()


def compare():
    import numpy as np
    from astropy.time import Time
    from astropy.coordinates import angular_separation
    from collections import Counter
    from datetime import date

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from ephemeris import Ephemeris

    extra = json.load(gzip.open(archive))
    assert not (extra.keys() & base.keys())
    allobs = {**base, **extra}
    positions = []
    skipped = Counter()
    for name, record in allobs.items():
        for line in record.splitlines():
            if line[14] not in "CBcA S":
                skipped[line[14]] += 1
                continue
            assert len(line) == 80 and line[44] in "+-"
            day = (
                (date(int(line[15:19]), int(line[20:22]), 1) - date(1858, 11, 17)).days
                + float(line[23:32])
                - 1
            )
            ra = 15 * sum(float(x) / 60**i for i, x in enumerate(line[32:44].split()))
            dec = sum(float(x) / 60**i for i, x in enumerate(line[45:56].split()))
            assert 0 <= ra < 360 and 0 <= dec <= 90
            positions.append((name, line, day, ra, dec if line[44] == "+" else -dec))
    t, a, b = np.array([p[2:] for p in positions]).T
    eph = Ephemeris(min(t.min(), 58000) - 2, max(t.max(), 59000) + 2)
    x, y = eph.predict_radec(Time(t, format="mjd").tdb.mjd)
    d = 3600 * np.degrees(angular_separation(*np.radians([x, y, a, b])))
    assert np.isfinite(d).all()
    out = dict(
        requested=dict(Counter(targets.values())),
        missing=sorted(targets.keys() - allobs.keys()),
        excluded_types=dict(skipped),
        date_range_mjd=[t.min(), t.max()],
    )
    measured = {r[0] for r in positions}
    out["no_position"] = sorted(allobs.keys() - measured)

    def stats(indices):
        closest = {}
        for i in sorted(indices, key=lambda i: d[i]):
            name, line = positions[i][:2]
            if name not in closest:
                closest[name] = dict(arcsec=round(float(d[i]), 4), obs80=line)
            if len(closest) >= 5:
                break
        return dict(
            names=len({positions[i][0] for i in indices}),
            rows=len(indices),
            within_60=sum(int(d[i] < 60) for i in indices),
            nearest=closest,
        )

    for label, names in [
        ("short", {n for n in targets if targets[n] == "short"}),
        ("unknown", {n for n in targets if targets[n] == "unknown"}),
        ("new", set(extra)),
        ("combined", set(allobs)),
    ]:
        ids = [i for i, p in enumerate(positions) if p[0] in names]
        out[label] = stats(ids)
    out["spacecraft"] = stats([i for i, p in enumerate(positions) if p[1][14] == "S"])
    import csv

    source = list(csv.DictReader(open("../../data/positions.csv")))
    out["subaru_times"] = {}
    for r in source:
        if r["site"] != "T09":
            continue
        indices = [
            i
            for i, p in enumerate(positions)
            if p[1][77:80] == "T09" and abs(p[2] - float(r["mjd_utc"])) < 2 / 86400
        ]
        out["subaru_times"][r["id"]] = stats(indices)
    Path("expanded.json").write_text(json.dumps(out, indent=2) + "\n")
    for k in ["short", "unknown", "new", "combined"]:
        print(
            k,
            out[k]["names"],
            out[k]["rows"],
            next(iter(out[k]["nearest"].items()), None),
        )
    print("Unmeasured", out["no_position"])


if "--fetch" not in sys.argv:
    compare()
