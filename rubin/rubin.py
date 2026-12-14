from lsst.daf.butler import Butler
from scipy.ndimage import map_coordinates

butler = Butler("dp2", collections="dp2")
ids = []
for v in visits[:5]:
    p = v["all21"]
    rows = butler.query_dimension_records(
        "visit_detector_region",
        where="band.name = :band AND visit_detector_region.region OVERLAPS POINT(:ra, :dec)",
        bind=dict(band="r", ra=p["ra"], dec=p["dec"]),
    )
    matches = [r.dataId["detector"] for r in rows if r.dataId["visit"] == v["visit"]]
    print(v["visit"], matches)
    assert len(matches) == 1
    ids.append(dict(instrument="LSSTCam", visit=v["visit"], detector=matches[0]))
images = [butler.get("visit_image", **key) for key in ids]


def extract(im, v, p):
    a = v["all21"]
    ra = a["ra"] + (grid[..., 0] + p[0]) / 3600 / np.cos(np.radians(a["dec"]))
    dec = a["dec"] + (grid[..., 1] + p[1]) / 3600
    u, w = im.getWcs().skyToPixelArray(ra.ravel(), dec.ravel(), degrees=True)
    xy = np.array([w - im.getY0(), u - im.getX0()])

    def sample(arr, order=1):
        return map_coordinates(arr, xy, order=order, cval=np.nan, output=float).reshape(
            x.shape
        )

    data = sample(im.image.array)
    noise = np.sqrt(sample(im.variance.array))
    bits = im.mask.getPlaneBitMask(["BAD", "SAT", "CR", "EDGE", "NO_DATA", "INTRP"])
    mask = sample(im.mask.array, 0)
    good = (
        np.isfinite(mask)
        & ((np.nan_to_num(mask).astype(int) & bits) == 0)
        & (noise > 0)
        & np.isfinite(data)
    )
    if good.sum() < 0.8 * data.size:
        return np.full_like(data, np.nan)
    return np.where(good, (data - np.median(data[good])) / noise, np.nan)
