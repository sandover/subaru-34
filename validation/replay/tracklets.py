"""Extract measured slow tracklets from an exact MPC isolated-observation snapshot."""

import argparse
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

import numpy as np

STATIONS = (
    "I41",
    "F51",
    "F52",
    "W84",
    "568",
    "X05",
    "V00",
    "T05",
    "T08",
    "W68",
    "G96",
    "703",
    "M22",
    "W94",
    "X06",
    "W57",
    "W85",
    "T09",
    "W92",
    "807",
    "695",
    "304",
    "I22",
    "T12",
)
START = "2012"
SYSTEM_EPOCH = date(1858, 11, 17).toordinal()


def read_row(line, dates):
    date_key = line[15:25]
    t = dates.get(date_key)
    if t is None:
        year, month, day = map(int, date_key.split())
        t = date(year, month, day).toordinal() - SYSTEM_EPOCH
        dates[date_key] = t
    fraction = float("0" + line[25:32].strip())
    h, m, s = map(float, line[32:44].split())
    d, dm, ds = map(float, line[45:56].split())
    ra = 15 * (h + m / 60 + s / 3600)
    dec = (d + dm / 60 + ds / 3600) * (-1 if line[44] == "-" else 1)
    return t + fraction, ra, dec


def fit(rows, minimum=3):
    obs = np.array(sorted(set(r[:3] for r in rows)))
    if len(obs) < minimum or np.ptp(obs[:, 0]) < 15 / 1440:
        return None
    unique_time = np.unique(obs[:, 0])
    if len(unique_time) < minimum:
        return None
    time = float(np.mean(obs[:, 0]))
    origin = obs[0, 1:]
    scale = 3600 * np.array([np.cos(np.deg2rad(origin[1])), 1])
    relative = obs[:, 1:] - origin
    relative[:, 0] = (relative[:, 0] + 180) % 360 - 180
    design = np.c_[np.ones(len(obs)), (obs[:, 0] - time) * 24]
    offsets = relative * scale
    coeff = np.linalg.lstsq(design, offsets, rcond=None)[0]
    rms = float(np.sqrt(np.mean(np.sum((offsets - design @ coeff) ** 2, axis=1))))
    speed = np.linalg.norm(coeff[1])
    if rms > 0.8 or not 0.12 <= speed <= 12:
        return None
    center = origin + coeff[0] / scale
    uncertainty = max(0.25, rms / np.sqrt(np.sum(design[:, 1] ** 2)))
    return {
        "t": time,
        "radec": center.tolist(),
        "rate": coeff[1].tolist(),
        "rms": rms,
        "rate_error": uncertainty,
        "observations": obs.tolist(),
        "obs80": [r[3] for r in rows],
    }


def screen(path):
    groups = defaultdict(list)
    counts, dates = Counter(), {}
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as stream:
        for row in stream:
            counts["snapshot_rows"] += 1
            line = row.rstrip("\r\n")
            if (
                len(line) != 80
                or not START <= line[15:19] <= "2026"
                or line[14] not in "CB"
            ):
                continue
            station = line[77:80]
            if station not in STATIONS:
                continue
            ident = line[:12].strip()
            if not ident:
                counts["blank_ids"] += 1
                continue
            try:
                time, ra, dec = read_row(line, dates)
            except (ValueError, TypeError):
                counts["parse_errors"] += 1
                continue
            counts["accepted_rows"] += 1
            night = int(time - 0.5)
            groups[(station, ident, night)].append((time, ra, dec, line))
    tracks = []
    for (station, ident, night), rows in groups.items():
        if len(rows) >= 3:
            counts["groups_with_three_rows"] += 1
            result = fit(rows)
            if result:
                tracks.append(
                    {"station": station, "id": ident, "night": night, **result}
                )
    counts["night_groups"] = len(groups)
    counts["slow_tracklets"] = len(tracks)
    return counts, sorted(tracks, key=lambda row: row["t"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("itf", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    counts, tracks = screen(args.itf)
    with args.itf.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    result = {
        "sha256": sha,
        "counts": counts,
        "station_counts": Counter(t["station"] for t in tracks),
        "tracks": tracks,
    }
    args.output.write_text(
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    )
    print(counts, flush=True)


if __name__ == "__main__":
    main()
