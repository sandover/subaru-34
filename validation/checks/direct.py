"""Search original astrometry for short orbits from Subaru's two discovery months."""

import json, sys, gzip
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.request import Request, urlopen
from astropy.time import Time
from astropy.coordinates import angular_separation
import numpy as np
from datetime import date

SYSTEM_EPOCH = date(1858, 11, 17).toordinal()


def optical(line):
    """MPC OBS80 may use decimal time, decimal minutes or decimal seconds."""
    if len(line) != 80 or line[14] not in "CB":
        return None
    y, m, d = line[15:32].split()
    day, fraction = d.split(".")
    t = (
        date(int(y), int(m), int(day)).toordinal()
        - SYSTEM_EPOCH
        + float("0." + fraction)
    )
    ra = 15 * sum(float(value) / 60**i for i, value in enumerate(line[32:44].split()))
    dec = sum(float(value) / 60**i for i, value in enumerate(line[45:56].split()))
    dec *= -1 if line[44] == "-" else 1
    if line[44] not in "+-" or not 0 <= ra < 360 or abs(dec) > 90:
        raise ValueError("invalid optical coordinate fields")
    return t, ra, dec, line[77:80]


sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ephemeris import Ephemeris

j = json.load(gzip.open("../../population/jpl-sbdb-tno.json.gz"))
rows = [dict(zip(j["fields"], r)) for r in j["data"]]
names = sorted(
    r["pdes"]
    for r in rows
    if r["data_arc"] is not None
    and float(r["data_arc"]) <= 30
    and (
        r["first_obs"][:7] in ["2015-07", "2016-09"]
        or r["last_obs"][:7] in ["2015-07", "2016-09"]
    )
)
control = json.load(gzip.open("observations.json.gz"))
allobs = {
    r["readable"]: control["responses"][r["packed"]]["payload"][0]["OBS80"]
    for r in control["sample"]
}
file = Path("subaru-months.json")
if file.exists():
    allobs.update(json.loads(file.read_text()))


def fetch(name):
    req = Request(
        "https://data.minorplanetcenter.net/api/get-obs",
        data=json.dumps(dict(desigs=[name], output_format=["OBS80"])).encode(),
        method="GET",
        headers={"Content-Type": "application/json"},
    )
    try:
        with urlopen(req, timeout=20) as resp:
            return name, json.load(resp)[0]["OBS80"]
    except Exception as e:
        print(name, str(e), flush=True)
        return name, None


print(len(names), len(set(names) - allobs.keys()), flush=True)
if "--refresh" in sys.argv:
    with ThreadPoolExecutor(max_workers=4) as pool:
        for name, lines in pool.map(fetch, [n for n in names if not allobs.get(n)]):
            if lines:
                allobs[name] = lines
    file.write_text(
        json.dumps({k: allobs[k] for k in names if k in allobs}, indent=2) + "\n"
    )
points = []
for name, lines in allobs.items():
    for line in lines.splitlines():
        row = optical(line)
        if row and 45000 < row[0] < 61600:
            points.append((name, *row))
t, a, b = np.array([p[1:4] for p in points]).T
eph = Ephemeris(min(t) - 2, max(t) + 2)
x, y = eph.predict_radec(Time(t, format="mjd").tdb.mjd)
d = np.degrees(angular_separation(*np.radians([x, y, a, b]))) * 3600
out = {"requested": len(names), "missing": [n for n in names if n not in allobs]}
for label, subset in [("months", set(names)), ("total", set(allobs))]:
    ids = [i for i, p in enumerate(points) if p[0] in subset]
    out[label] = dict(
        objects=len(set(points[i][0] for i in ids)),
        positions=len(ids),
        closest=[
            dict(row=points[i], arcsec=d[i])
            for i in sorted(ids, key=lambda i: d[i])[:5]
        ],
    )
print(out)
Path("direct.json").write_text(json.dumps(out, indent=2) + "\n")
