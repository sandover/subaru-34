"""Check all 330 saved pointings and replay 183 detector footprints offline."""
from pathlib import Path
import json
import sys

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
import orbit


def read(path):
    return json.loads((here / path).read_text())


def pointings():
    for year in read("decam-index.json"):
        for r in year["rows"]:
            yield (str(r["EXPNUM"]), "DECam", "807", Time(r["DATE-OBS"]).mjd,
                   r["ra_center"], r["dec_center"], r["exposure"])
    for year in read("eso-index.json"):
        for r in year["rows"]:
            yield (r["dp_id"], r["instrument"], "309", float(r["mjd_obs"]),
                   float(r["ra"]), float(r["dec"]), float(r["exposure"]))


def sample(branch):
    ra, dec = branch["radec_deg"]
    theta = np.linspace(0, 2*np.pi, 72, endpoint=False)
    eig, rot = np.linalg.eigh(branch["en_cov_arcsec2"])
    ring = rot @ np.diag(3*np.sqrt(eig)+.5) @ [np.cos(theta), np.sin(theta)]
    offsets = np.column_stack((np.zeros(2), ring))
    return [ra, dec] + offsets.T / [3600*np.cos(np.deg2rad(dec)), 3600]


rows = list(pointings())
assert len(rows) == len(set(r[0] for r in rows)) == 330
tracks = [dict(t=mjd+sec/172800, station=site, radec=[ra, dec])
          for _, _, site, mjd, ra, dec, sec in rows]
codes = orbit.sites(orbit.DATA / "sites.txt") | orbit.sites(here / "309.txt")
t, obs, _, centers, _ = orbit.geometry(tracks, codes)
project = orbit.integrator(orbit.epoch, t-orbit.epoch, obs, 1.0)
state = read("../results/orbit.json")["first_21"]["state_au_au_per_day"]
rays = project(np.array(state))
dist = np.rad2deg(2*np.arcsin(np.linalg.norm(centers-rays, axis=1)/2))
radii = {"DECam": 1.21, "OMEGACAM": .72, "ERIS": 1.0}
hits = {}
for name, radius in radii.items():
    group = [i for i, r in enumerate(rows) if r[1] == name]
    nearest = min(group, key=dist.__getitem__)
    print(name, len(group), rows[nearest][0], dist[nearest])
    for i in group:
        if dist[i] <= radius + 120/3600:
            x, y, z = rays[i]
            hits[rows[i][0]] = [np.rad2deg(np.arctan2(y, x)) % 360, np.rad2deg(np.arcsin(z))]
assert set(hits) == {str(r["EXPNUM"]) for r in read("decam-positions.json")}
saved = {r["exp"]: r for r in read("detectors.json")}
for r in read("decam-positions.json"):
    exp = r["EXPNUM"]
    points = np.vstack([sample(p) for p in r["paths"].values()])
    chips = read(r["md5sum"]+".json")[1:]
    assert len(chips) == 61
    margins = []
    for chip in chips:
        assert chip["md5sum"] == r["md5sum"]
        header = {k[4:]: v for k, v in chip.items()
                  if k.startswith("hdu:") and k != "hdu:hdu_idx" and v is not None}
        shape = np.array([header["NAXIS1"], header["NAXIS2"]])
        wcs = WCS(fits.Header(header), naxis=2)
        xy = wcs.all_world2pix(np.vstack([points, hits[str(exp)]]), 0)
        margins.append(np.minimum(xy, shape-1-xy).min(axis=1))
    historical = np.max(np.array(margins)[:, :-1])
    nominal = np.max(np.array(margins)[:, -1])
    print(exp, historical, nominal)
    np.testing.assert_allclose(historical, saved[exp]["chips"][0]["best_margin"], atol=.01)
    assert max(historical, nominal) < 0

queries = read("hsc-index.json")
assert {m["Image"] for m in queries[0]["matches"]} == {r["frame"] for r in read("hsc-positions.json")}
for row in read("hsc-positions.json"):
    for name, path in row["paths"].items():
        query, = [q for q in queries if q["sample"] == row["frame"]+" "+name]
        np.testing.assert_allclose(query["radec_deg"], path["radec_deg"])
        assert not query["matches"]
print("Six HSC centers miss the index. Both control visits recovered.")
