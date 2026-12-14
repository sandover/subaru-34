"""Check per-visit camera coverage in the CADC fixed-position index."""
import csv
import io
import json
import math
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from pathlib import Path
from urllib.parse import urlencode, parse_qs, urlparse

FIXED = "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/fixedssos.pl"


def sample(row):
    visit = row["archive_id"]
    ra, dec = row["all_ra_deg"], row["all_dec_deg"]
    args = dict(pos=f"{ra},{dec}", extres="yes", xyres="yes", format="tsv")
    url = f"{FIXED}?{urlencode(args)}"
    table = subprocess.check_output([
        "curl", "-fsSL", "--retry", "2", "--max-time", "50", url
    ]).decode(errors="replace")
    reader = csv.DictReader(io.StringIO(table), delimiter="\t")
    if "Image" not in reader.fieldnames:
        raise ValueError(f"No image index for {visit}")
    matches = [
        {k: r[k] for k in reader.fieldnames if k != "Datalink"}
        for r in reader if r["Image"] == visit
    ]
    return dict(visit=visit, url=url, matches=matches)


def main():
    with open("predictions.csv") as src:
        visits = list(csv.DictReader(src))
    path = Path("camera.json")
    if "--refresh" in sys.argv:
        with ThreadPoolExecutor(3) as pool:
            rows = list(pool.map(sample, visits))
        path.write_text(json.dumps(rows, indent=2) + "\n")
    rows = json.loads(path.read_text())
    assert len(rows) == len(visits) == 22
    nights = {}
    for forecast, result in zip(visits, rows):
        pos = parse_qs(urlparse(result["url"]).query)["pos"]
        assert pos == [forecast["all_ra_deg"] + "," + forecast["all_dec_deg"]]
        assert result["visit"] == forecast["archive_id"]
        for item in result["matches"]:
            assert item["Image"] == result["visit"]
            assert item["Filter"] == forecast["filter"]
            assert float(item["Exptime"]) == float(forecast["seconds"])
            mid = datetime.fromisoformat(item["Date/Time"]) + timedelta(
                seconds=float(item["Exptime"]) / 2)
            assert mid == datetime.fromisoformat(forecast["assumed_midpoint_utc"])
            assert item["Image_target"] == "SSP-Deep-DEEP2-3"
            if float(item["Exptime"]) >= 180:
                nights.setdefault(mid.date(), []).append(forecast)
        if not result["matches"]:
            print(result["visit"], "absent at prediction")
    for date, points in nights.items():
        a, b = points[0], points[-1]
        dx = (float(b["all_ra_deg"]) - float(a["all_ra_deg"])) * math.cos(
            math.radians(float(a["all_dec_deg"])))
        dy = float(b["all_dec_deg"]) - float(a["all_dec_deg"])
        print(date, len(points), "long exposures",
              f"{3600 * math.hypot(dx, dy):.2f} arcsec predicted",
              [int(x["archive_id"][4:-2]) for x in points])


if __name__ == "__main__":
    main()
