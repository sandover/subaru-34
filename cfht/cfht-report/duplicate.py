"""Read-only near-duplicate query at the remeasured positions plus a known control."""

from pathlib import Path
import json, sys, subprocess
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.time import Time

rows = json.load(open("../cfht-centers/results.json"))
obs = []
for row in rows:
    if row["reject"]:
        continue
    d = Time(row["utc"]).datetime
    day = (
        d.day + ((d.hour * 60 + d.minute) * 60 + d.second + d.microsecond / 1e6) / 86400
    )
    sky = SkyCoord(*row["radec_deg"], unit="deg")
    ra = sky.ra.to_string(unit=u.hour, sep=" ", precision=2, pad=True)
    dec = sky.dec.to_string(unit=u.deg, sep=" ", precision=1, pad=True, alwayssign=True)
    for site in ["T14", "568", "267"]:
        obs.append(
            f"     H999999  C2012 07 {day:08.5f} {ra:<12}{dec:<12}".ljust(77) + site
        )
control = (
    "     K19V58D 4C2019 11 29.20579 23 29 29.14 -00 42 44.6          25.6 r1~8WnST09"
)
obs.append(control)
assert all(len(r) == 80 for r in obs)
url = "https://data.minorplanetcenter.net/api/cnd"
payload = dict(
    obs=obs, time_separation_s=60, angle_separation_arcsec=10, omit_separation=False
)
if "--refresh" in sys.argv:
    result = json.loads(
        subprocess.check_output(
            [
                "curl",
                "-fsSL",
                "--max-time",
                "35",
                "-X",
                "GET",
                "-H",
                "Content-Type: application/json",
                "--data-binary",
                "@-",
                url,
            ],
            input=json.dumps(payload).encode(),
        )
    )
    Path("duplicates.json").write_text(
        json.dumps(dict(url=url, payload=payload, result=result), indent=2) + "\n"
    )
data = json.load(open("duplicates.json"))
assert data["payload"] == payload
print("Checking", len(obs) - 1, "candidate positions and a known control")
hits = data["result"]["results"]
assert (
    set(hits) == set(obs) and hits[control] and all(hits[k] is None for k in obs[:-1])
)
