"""Check the public astrometry exports against the fit inputs and original records."""

import csv
from datetime import datetime, timedelta
from pathlib import Path


def table(name):
    with open(name, newline="") as stream:
        return list(
            csv.DictReader(stream, delimiter="|" if name.endswith(".psv") else ",")
        )


def export(name):
    rows = table("astrometry/" + name + ".psv")
    values = [
        (
            datetime.fromisoformat(r["obsTime"].removesuffix("Z")),
            r["stn"],
            float(r["ra"]),
            float(r["dec"]),
        )
        for r in rows
    ]
    assert len(set((r[0], r[1]) for r in values)) == len(rows)
    return set(values)


def compare(published, source):
    for (t, s, a, d), (u, z, b, e) in zip(
        sorted(published), sorted(source), strict=True
    ):
        assert (
            abs((t - u).total_seconds()) <= 0.001
            and s == z
            and max(abs(a - b), abs(d - e)) < 1e-9
        ), (t, u, s, z, a, b, d, e)


def angle(field):
    h, m, s = map(float, field.split())
    return h + m / 60 + s / 3600


def original(line):
    y, m, day = line[15:32].split()
    time = datetime(int(y), int(m), 1) + timedelta(days=float(day) - 1)
    dec = angle(line[45:56]) * (-1 if line[44] == "-" else 1)
    return time, line[77:80], 15 * angle(line[32:44]), dec


def check():
    published = export("primary")
    reports = export("original")
    compare(
        reports,
        [
            original(line)
            for line in Path("astrometry/original.obs").read_text().splitlines()
        ],
    )
    assert len(published) == 21 and len(reports) == 14
    rows = table("data/positions.csv")
    compare(
        published,
        [
            (
                datetime.fromisoformat(r["utc"]),
                r["site"],
                float(r["ra_deg"]),
                float(r["dec_deg"]),
            )
            for r in rows
            if r["sigma_arcsec"]
        ],
    )
    added = export("additional")
    assert not added & reports
    assert published == added | reports
    import json

    compare(
        export("excluded"),
        [
            (
                datetime.fromisoformat(r["utc"]),
                r["site"],
                float(r["ra_deg"]),
                float(r["dec_deg"]),
            )
            for r in rows
            if not r["sigma_arcsec"]
        ],
    )
    filed = table("astrometry/filed-2012.psv")
    centers = [
        r
        for r in json.loads(Path("cfht/cfht-centers/results.json").read_text())
        if r["band"] == "R" and not r["reject"]
    ]
    assert len(centers) == len(filed) == 4
    assert {r[0] for r in export("excluded")} == {r[0] for r in export("filed-2012")}
    assert not {r[0] for r in published} & {r[0] for r in export("excluded")}
    for row, center in zip(filed, centers, strict=True):
        assert row["stn"] == "T14" and row["obsTime"] == center["utc"] + "Z"
        for key, value in zip(
            ("ra", "dec", "rmsRA", "rmsDec"),
            center["radec_deg"] + center["sigma_en_arcsec"],
            strict=True,
        ):
            assert row[key] == format(value, ".3f" if key.startswith("rms") else ".7f")
    print(
        f"Confirmed {len(published)} fit positions and {len(reports)} original reports."
    )


if __name__ == "__main__":
    check()
