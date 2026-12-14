"""Repeat the comparison at the precise D3 anchor from Earth's center."""

import csv, json, subprocess, sys
from pathlib import Path
from urllib.parse import urlencode
from astropy.coordinates import SkyCoord

row = next(
    r
    for r in csv.DictReader(open("../../data/positions.csv"))
    if r["id"] == "D3"
)
params = dict(
    COMMAND="100126;",
    CENTER="500@399",
    EPHEM_TYPE="OBSERVER",
    QUANTITIES="1",
    ANG_FORMAT="DEG",
    CSV_FORMAT="YES",
    EXTRA_PREC="YES",
    MAKE_EPHEM="YES",
    OBJ_DATA="NO",
    TLIST=str(float(row["mjd_utc"]) + 2400000.5),
)
url = "https://ssd.jpl.nasa.gov/api/horizons.api?format=json&" + urlencode(
    {k: "'" + v + "'" for k, v in params.items()}
)
path = Path("anchor.json")
if "--refresh" in sys.argv:
    result = json.loads(
        subprocess.check_output(["curl", "-fsSL", "--max-time", "30", url])
    )["result"]
    assert "$$SOE" in result
    path.write_text(json.dumps(dict(url=url, result=result), indent=2) + "\n")
r = (
    json.loads(path.read_text())["result"]
    .split("$$SOE")[1]
    .strip()
    .splitlines()[0]
    .split(",")
)
print(
    r,
    SkyCoord(float(row["ra_deg"]), float(row["dec_deg"]), unit="deg")
    .separation(SkyCoord(float(r[3]), float(r[4]), unit="deg"))
    .arcsec,
)
