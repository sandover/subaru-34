"""Check per-visit camera coverage in the CADC fixed-position index."""
import csv
import json
import math
import sys
from datetime import datetime, timedelta
from pathlib import Path
from urllib.parse import parse_qs, urlparse

def main():
    with open("predictions.csv") as src:
        visits = list(csv.DictReader(src))
    path = Path("camera.json")
    if len(sys.argv) != 1:
        raise SystemExit("Use the saved camera.json. This replay makes no archive requests.")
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
