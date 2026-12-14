"""Check the nominal path with the header's 2MASS J aperture definition."""

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from pathlib import Path
import json, sys, hashlib, csv

p = Path(sys.argv[1])
im, h = fits.getdata(p, header=True)
r = list(csv.DictReader(open("cpapir-candidate-predictions.csv")))[-1]
x, y = WCS(h).all_world2pix([[float(r["ra_deg"]), float(r["dec_deg"])]], 0)[0]


def flux(x, y):
    a, b = round(x), round(y)
    z = im[b - 10 : b + 11, a - 10 : a + 11].astype(float)
    j, i = np.mgrid[-10:11, -10:11]
    d = np.hypot(i + a - x, j + b - y) / h["PIXFWHM"]
    return float((z[d <= 1] - np.median(z[(d >= 2) & (d <= 3)])).sum())


control = np.array(
    [
        flux(x + i, y + j)
        for i in range(-120, 121, 20)
        for j in range(-120, 121, 20)
        if i or j
    ]
)
center = np.nanmedian(control)
noise = 1.4826 * np.nanmedian(abs(control - center))
out = dict(
    source="https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/data/pub/OMM/"
    + r["image"]
    + ".fits",
    sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
    x=x,
    y=y,
    header_limit=h["MAG5SIG"],
    local_limit=h["PZERO"] - 2.5 * np.log10(5 * noise),
    control_count=int(np.isfinite(control).sum()),
    target_score=(flux(x, y) - center) / noise,
)
print(out)
Path("cpapir.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
