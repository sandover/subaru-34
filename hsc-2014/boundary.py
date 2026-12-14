"""Retest October visits with control offsets to check whether footprints vary."""
import csv
import io
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

from coverage import FIXED

with open("predictions.csv") as src:
    predictions = list(csv.DictReader(src))
october = [row for row in predictions if row["assumed_midpoint_utc"].startswith("2014-10")]


def fetch(pos):
    url = FIXED + "?" + urlencode(dict(pos=pos, extres="no", xyres="no", format="tsv"))
    raw = subprocess.check_output(["curl", "-fsSL", "--retry", "2", "--max-time", "45", url])
    table = csv.DictReader(io.StringIO(raw.decode(errors="replace")), delimiter="\t")
    if "Image" not in table.fieldnames:
        raise ValueError(url)
    expected = {row["archive_id"] for row in predictions}
    targets = {row["Image"]: row["Image_target"] for row in table if row["Image"] in expected}
    return dict(url=url, targets=targets)


path = Path("boundary.json")
if "--refresh" in sys.argv:
    # One control near September 22 and six October samples per band.
    centers = ["350.48458,-1.415318"]
    for row in (october[3], october[8]):
        ra, dec = float(row["all_ra_deg"]), float(row["all_dec_deg"])
        for dx, dy in ((0, 0), (-10, 0), (10, 0), (0, -10), (0, 10), (180, 180)):
            centers.append(f"{ra+dx/3600:.7f},{dec+dy/3600:.7f}")
    with ThreadPoolExecutor(3) as pool:
        data = list(pool.map(fetch, centers))
    path.write_text(json.dumps(data, indent=2) + "\n")

for r in json.loads(path.read_text()):
    missing = [q["archive_id"][4:-2] for q in october if q["archive_id"] not in r["targets"]]
    print(r["url"].split("pos=")[1].split("&")[0], len(r["targets"]), missing)
