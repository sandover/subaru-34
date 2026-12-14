"""Compare candidate to measured positions of the closest date-screen objects."""

import gzip, json, sys
from pathlib import Path
from datetime import date
from urllib.request import Request, urlopen
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time

sys.path.insert(0, "../validation")
from ephemeris import Ephemeris

names = ["K15N61S", "K16QF8Z", "K16RA5R", "K15N61U", "K15OL3V", "K15N45Y", "K16Ee2V"]
path = Path("nearby.json")
if "--refresh" in sys.argv:
    cache = json.load(gzip.open("../validation/checks/observations.json.gz"))["responses"]
    data = {}
    for k in names:
        if k in cache:
            records = cache[k]["payload"]
        else:
            req = Request(
                "https://data.minorplanetcenter.net/api/get-obs",
                data=json.dumps(dict(desigs=[k], output_format=["OBS80"])).encode(),
                method="GET",
                headers={"Content-Type": "application/json"},
            )
            with urlopen(req, timeout=25) as resp:
                records = json.load(resp)
        data[k] = records[0]["OBS80"].splitlines()
        assert k in data[k][0]
        path.write_text(json.dumps(data, indent=2) + "\n")
eph = Ephemeris(55000, 60000)
for k, rows in json.loads(path.read_text()).items():
    times = []
    sky = []
    for r in rows:
        day = float(r[23:32])
        times.append(
            (date(int(r[15:19]), int(r[20:22]), 1) - date(1858, 11, 17)).days + day - 1
        )
        sky.append(r[32:56].strip())
    t = Time(times, format="mjd").tdb.mjd
    assert t.min() > 55000 and t.max() < 60000
    a, b = eph.predict_radec(t)
    d = (
        SkyCoord(a, b, unit="deg")
        .separation(SkyCoord(sky, unit=("hourangle", "deg")))
        .arcsec
    )
    print(k, len(d), min(d), max(d))
