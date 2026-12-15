"""Check prediction order on the native 2019 images without peak fitting."""
from pathlib import Path
import hashlib
from itertools import permutations
import json
import sys

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

here = Path(__file__).resolve().parent
inputs = json.loads((here.parent / "blanco-2019/inputs.json").read_text())


def check(name):
    group = inputs[name]
    predicted = np.array([r["radec"] for r in group["directions"]])
    directions = np.vstack((predicted, predicted.mean(axis=0)))
    measured = []
    for record in group["frames"]:
        path = Path(sys.argv[1]) / record["file"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == record["sha256"]
        with fits.open(path) as f:
            assert f[0].header["EXPNUM"] == record["exp"]
            wcs = WCS(f[1].header, naxis=2)
            image = f[1].data
        fluxes = []
        for x, y in wcs.all_world2pix(directions, 0):
            # Weighted aperture and a concentric annulus, in native pixels.
            v, u = np.mgrid[-16:17,-16:17]
            patch = image[v+round(y),u+round(x)].astype(float)
            assert np.isfinite(patch).all()
            radius = np.hypot(u+round(x)-x,v+round(y)-y)
            bg = patch[(radius>=9)&(radius<=15)]
            weight = np.exp(-.5*(radius/1.8)**2)
            sky = np.median(bg)
            noise = 1.4826*np.median(np.abs(bg-sky))
            fluxes.append(float(np.sum((patch-sky)*weight)/np.linalg.norm(weight)/noise))
        measured.append(fluxes)
    matrix = np.array(measured)
    n = len(matrix)
    def rank(indices):
        actual = matrix[indices,indices].sum()
        scores = [matrix[indices,list(order)].sum() for order in permutations(indices)]
        return dict(real=float(actual),stationary=float(matrix[indices,-1].sum()),
                    reverse=float(matrix[indices,indices[::-1]].sum()),
                    as_high=int(np.sum(scores>=actual)),orders=len(scores))
    return dict(exposures=[r["exp"] for r in group["frames"]],
                scores=measured,full=rank(list(range(n))),
                omissions=[rank([j for j in range(n) if j!=i]) for i in range(n)])


results = {name:check(name) for name in ("RG158","candidate")}
for key,r in results.items():
    print(key,r["full"],[o["as_high"] for o in r["omissions"]])
if "--verify" in sys.argv:
    expected = json.loads((here / "order.json").read_text())
    for key,r in results.items():
        np.testing.assert_allclose(r["scores"], expected[key]["scores"], atol=1e-5)
        for field in ("full","omissions"):
            assert [x["as_high"] for x in np.atleast_1d(r[field])] == [
                x["as_high"] for x in np.atleast_1d(expected[key][field])]
else:
    (here / "order.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
