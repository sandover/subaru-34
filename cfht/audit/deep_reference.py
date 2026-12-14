"""Fit July 18 CFHT frames after subtraction of DECam Legacy Surveys DR10.

Run with paths to the CFHT FITS cache and the DR10 grz FITS cutout.
"""
from datetime import datetime
import hashlib
import json
from pathlib import Path
import sys
import warnings

from astropy.io import fits
from astropy.time import Time
from astropy.wcs import FITSFixedWarning, WCS
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, spline_filter
from scipy.optimize import least_squares, minimize

warnings.filterwarnings("ignore", category=FITSFixedWarning)
HERE = Path(__file__).resolve().parent
PIX = 0.187
DR10_PIX = 0.262
ORIGIN = np.array([349.0734780479, -1.8482720388])
SCALE = np.array([np.cos(np.deg2rad(ORIGIN[1])), 1]) * 3600
HALF = 175
Y, X = np.mgrid[-HALF:HALF+1, -HALF:HALF+1] * PIX
R = np.hypot(X, Y)
REF_URL = ("https://www.legacysurvey.org/viewer/fits-cutout?ra=349.0734780479"
           "&dec=-1.8482720388&pixscale=0.262&size=400&layer=ls-dr10&bands=grz")


def load(name):
    return json.loads((HERE.parent / name).read_text())


def mad(a):
    return 1.4826 * np.median(abs(a - np.median(a)))


def sample(image, x, y, *, prefilter=True):
    return map_coordinates(image, [y, x], order=3, cval=0, prefilter=prefilter)


def fluxmap(image, sigma):
    # Single-source flux with a background estimated on a broader scale.
    return ((gaussian_filter(image, sigma) - gaussian_filter(image, 4*sigma))
            * 4*np.pi*sigma**2 / (1 - 2/17))


def fit_frame(cache, key, plate, photo, dr10, wref):
    image, header = fits.getdata(cache / key, 1, header=True)
    world = ORIGIN + np.column_stack([X.ravel(), Y.ravel()]) / SCALE
    xy = WCS(header).celestial.all_world2pix(world, 0)
    dx, dy = ((xy - plate["center"]) / 1000).T
    xy += np.column_stack([np.ones_like(dx), dx, dy, dx*dx, dx*dy, dy*dy]) @ np.array(plate["correction"])
    x, y = xy.T.reshape(2, *X.shape)
    valid = (x > 37) & (x < 2074) & (y > 5) & (y < 4606)
    i, j = np.clip(np.rint(y).astype(int), 0, image.shape[0]-1), np.clip(np.rint(x).astype(int), 0, image.shape[1]-1)
    valid &= (image[i, j] > 0) & (image[i, j] < 40000)
    x0, x1 = int(x.min())-4, int(x.max())+5
    y0, y1 = int(y.min())-4, int(y.max())+5
    assert x0 >= 0 and y0 >= 0 and x1 <= image.shape[1] and y1 <= image.shape[0]
    cut = image[y0:y1, x0:x1].astype(float)
    native = sample(cut, x-x0, y-y0)
    native = (native - np.median(native[valid])) * 10**(.4*(25-photo["zp"]))
    xr, yr = wref.all_world2pix(world, 0).T.reshape(2, *X.shape)
    deep = sample(dr10, xr, yr) * (PIX/DR10_PIX)**2 * 10
    # Give the sharper CFHT image enough blur to match the DECam coadd.
    smoothing = 2.0
    target = gaussian_filter(np.where(valid, native, 0), smoothing)
    weight = (gaussian_filter(valid.astype(float), 4) > .999) & (R > 6) & (R < 29)
    weight &= (np.abs(target) < .5) & (np.abs(deep) < .5)
    sampled = weight.copy()
    sampled[1::2] = False
    sampled[:, 1::2] = False
    a, b = np.where(sampled)
    sigmax = np.hypot(smoothing, photo["sigma"])
    sky_noise = mad(target[weight & (abs(deep) < .005)])

    def model(pars, full=False):
        blur, sx, sy, scale, c, ax, ay = pars
        src = gaussian_filter(deep, blur)
        if full:
            return scale * sample(src, X/PIX+HALF+sx, Y/PIX+HALF+sy) + c + ax*X + ay*Y
        return scale * sample(src, b+sx, a+sy) + c + ax*X[a,b] + ay*Y[a,b]

    fit = least_squares(lambda q: model(q)-target[a,b], [1.5, 0, 0, 1, 0, 0, 0],
                        bounds=([.3,-2,-2,.6,-.1,-.01,-.01], [3.5,2,2,1.4,.1,.01,.01]),
                        loss="soft_l1", f_scale=sky_noise, max_nfev=30)
    static = model(fit.x, full=True)
    usable = gaussian_filter(valid.astype(float), 4*sigmax) > .99
    residual = target-static
    maps = np.array([fluxmap(arr, sigmax) for arr in (target, static, residual)])
    noise = mad(maps[2, usable & (R > 8) & (R < 25)])
    stamp = {k: float(v) for k, v in zip(
        ("kernel_sigma_pixel", "kernel_dx_pixel", "kernel_dy_pixel", "scale", "offset", "x_gradient", "y_gradient"), fit.x)}
    mid_mjd = header["MJD-OBS"] + header["EXPTIME"]/2/86400
    stamp.update(midpoint=Time(mid_mjd, format="mjd").isot, noise25=noise,
                 effective_psf_sigma_arcsec=sigmax*PIX)
    return maps, usable, noise, sigmax, stamp


def interpolate(maps, pos):
    return np.array([sample(m, [x/PIX+HALF], [y/PIX+HALF], prefilter=False)[0]
                     for m, (x,y) in zip(maps, pos)])


def fit_tracks(maps, times, weights, rate, controls, synthetic=None):
    def fit_one(offset, kind, added):
        if kind == "forecast":
            return estimate(offset, rate, added)
        if kind == "stationary":
            offset = offset + np.average(times, weights=weights)*rate
        bounds = [(-.85,.85)]*2 + ([(-3,3)]*2 if kind == "free" else [])
        def cost(p):
            vel = p[2:] if kind == "free" else np.zeros(2)
            return -estimate(offset+p[:2], vel, added)["score"]
        initial = [[0,0,*v] for v in [rate, [0,0], [-2,1], [2,-1]]] if kind == "free" else [[0,0],[-.5,-.5],[.5,.5]]
        fit = min((minimize(cost, p, bounds=bounds, method="L-BFGS-B") for p in initial), key=lambda q:q.fun)
        vel = fit.x[2:] if kind == "free" else np.zeros(2)
        return estimate(offset+fit.x[:2], vel, added)

    def estimate(position, velocity, added):
        coords = position + times[:,None]*velocity
        flux = interpolate(maps, coords)
        if added is not None:
            coords0, width, amplitude = added
            d2 = np.sum((coords-coords0)**2, axis=1)
            flux += amplitude * (np.exp(-.25*d2/width**2)
                     - (2/17)*np.exp(-d2/(34*width**2))) / (1-2/17)
        combined = np.average(flux, weights=weights)
        return dict(position=position.tolist(), velocity=velocity.tolist(), per_frame_flux25=flux.tolist(),
                    flux25=combined, score=combined*np.sqrt(weights.sum()))

    return [{kind: fit_one(offset, kind, added) for kind in ("forecast","stationary","free")}
            for offset, added in zip(controls, synthetic or [None]*len(controls))]


def motion_gain(fit):
    return max(fit["free"]["score"], 0)**2 - max(fit["stationary"]["score"], 0)**2


def describe_reference(image, wcs, positions):
    # 1.0 arcsec FWHM, close to the local stellar profile in the reference.
    s = 1.0/2.355/DR10_PIX
    filtered = fluxmap(image.astype(float), s)
    x, y = wcs.all_world2pix(ORIGIN + positions/SCALE, 0).T
    center_x, center_y = wcs.all_world2pix([ORIGIN], 0)[0]
    v, u = np.indices(filtered.shape)
    radius = np.hypot(u-center_x, v-center_y)*DR10_PIX
    background = filtered[(radius > 6) & (radius < 25)]
    median, scatter = np.median(background), mad(background)
    local = filtered[radius < 1.0] - median
    return dict(flux_nanomaggies_at_forecast=(sample(filtered,x,y)-median).tolist(),
                peak_nanomaggies_within_1arcsec=float(local.max()),
                local_scatter_nanomaggies=scatter,
                approximate_5scatter_depth_ab=22.5-2.5*np.log10(5*scatter))


def plot_red(data, weights, predicted, fitted, stamps):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 3, sharex=True, sharey=True, figsize=(9, 6),
                             layout="constrained")
    extent = np.array([-1, 1, -1, 1])*(HALF+.5)*PIX
    view = [
        (np.average(data[:,0], weights=weights, axis=0), "CFHT red, sky-aligned average", True),
        (np.average(data[:,1], weights=weights, axis=0), "DECam static model", True),
        *[(frame[2], f"CFHT minus DECam, {stamp['midpoint'][11:16]} UTC", False)
          for frame, stamp in zip(data, stamps)],
    ]
    for i, (ax, (image, title, stacked)) in enumerate(zip(axes.flat, view)):
        ax.imshow(image, origin="lower", extent=extent, vmin=-.6, vmax=2.5, cmap="gray")
        if stacked:
            ax.plot(*predicted[[0,-1]].T, color="#ffbd52", linewidth=1, linestyle="--")
            ax.scatter(*predicted[[0,-1]].T, s=55, edgecolors="#ffbd52", facecolors="none")
        else:
            ax.scatter(*predicted[i-2], s=90, edgecolors="#ffbd52", facecolors="none")
            ax.scatter(*fitted[i-2], s=30, marker="+", color="#43dfea")
        ax.set_title(title, fontsize=10)
        ax.set(xlim=(-4.2, 3.6), ylim=(-3.7, 3.7))
    fig.supxlabel("East offset (arcseconds)   •   Gold: forecast   •   Cyan: fitted red track")
    fig.supylabel("North offset (arcseconds)")
    fig.suptitle("July 18, 2012   |   A red point remains after subtracting the static sky")
    fig.savefig(HERE / "july18-deep-reference.png", dpi=170)
    plt.close(fig)


def main(cache, reference, *, plot=False):
    forecast, plates, photo = load("forecast.json"), load("plates.json"), load("comparison.json")["frames"]
    deep, head = fits.getdata(reference, header=True)
    wref = WCS(head).celestial
    out = dict(reference_url=REF_URL, reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
               epoch="2012-07-18T11:36:00", origin_deg=ORIGIN.tolist(), filters={})

    # Keep the central track hidden among a reproducible set for identical fits.
    rng = np.random.default_rng(22120718)
    angles = np.arange(12)*2*np.pi/12
    offsets = np.vstack([np.zeros((1,2))] + [
        radius*np.c_[np.cos(angles+angle),np.sin(angles+angle)]
        for radius, angle in zip([8, 13, 18, 23], rng.uniform(0, 2*np.pi, 4))])
    order = rng.permutation(len(offsets))
    for band, plane in [("R", 1), ("G", 0)]:
        keys = [key for key in photo if forecast[key]["midpoint"].startswith("2012-07-18")
                and forecast[key]["filter"].startswith(band)]
        data, usable, noise, width, stamps = map(np.asarray, zip(*[
            fit_frame(cache, k, plates[k], photo[k], deep[plane], wref) for k in keys]))
        epoch = datetime.fromisoformat(out["epoch"])
        times = np.array([(datetime.fromisoformat(s["midpoint"])-epoch).total_seconds()/3600
                          for s in stamps])
        for k, stamp in zip(keys, stamps):
            stamp["offset_from_forecast_midpoint_seconds"] = (
                datetime.fromisoformat(stamp["midpoint"])-datetime.fromisoformat(forecast[k]["midpoint"])
            ).total_seconds()
        predicted = (np.array([forecast[k]["combined"] for k in keys])-ORIGIN)*SCALE
        rate, position = np.polyfit(times, predicted, 1)
        centers = offsets + position
        weights = 1/noise**2
        fitted_maps = np.array([[spline_filter(im) for im in frame] for frame in data])
        print(band, "frames", stamps.tolist(), flush=True)
        chosen = []
        for idx in order:
            x, y = np.rint(centers[idx]/PIX+HALF).astype(int)
            if usable[:, y-15:y+16, x-15:x+16].all():
                chosen.append(idx)
        fits_all = fit_tracks(fitted_maps[:,2], times, weights, rate, centers[chosen])
        fits_all = dict(zip(map(int, chosen), fits_all))
        candidate = fits_all[0]
        print(band, "candidate", candidate, flush=True)
        control_ids = [i for i in chosen if i]
        planted = {}
        for flux, kind in [(.8, "moving"), (1.8, "moving"), (.8, "fixed"), (1.8, "fixed")]:
            truth = rate if kind == "moving" else np.zeros(2)
            shift = times[:,None]*truth
            if kind == "fixed":
                shift = shift + np.average(times, weights=weights)*rate
            added = [(centers[i] + shift, width*PIX, flux) for i in control_ids]
            trial = fit_tracks(fitted_maps[:,2], times, weights, rate, centers[control_ids], added)
            delta = np.array([np.array(t["free"]["velocity"])-truth for t in trial])
            recovered = [t["forecast"]["flux25"] for t in trial]
            errors = np.linalg.norm(delta, axis=1)
            gains = [motion_gain(t) for t in trial]
            planted[f"{kind}_{flux}"] = dict(
                n=len(delta), signed_velocity_error_16_50_84=np.percentile(delta, [16,50,84], axis=0).tolist(),
                rate_distance_16_50_84=np.percentile(errors, [16,50,84]).tolist(),
                recovered_forecast_flux25_16_50_84=np.percentile(recovered, [16,50,84]).tolist(),
                counts_free_velocity_within_0p5=int(np.sum(errors<.5)),
                counts_motion_gain_at_least_candidate=sum(gain>=motion_gain(candidate) for gain in gains),
                recovered_velocity=[t["free"]["velocity"] for t in trial], motion_gain=gains)

        local = {k: interpolate(fitted_maps[:,i], predicted).tolist()
                 for i, k in enumerate(("native","static","residual"))}
        result = dict(frame_names=keys, frame_parameters=stamps.tolist(), predicted_velocity_arcsec_hr=rate.tolist(),
                      predicted_positions_arcsec=predicted.tolist(), flux25_at_prediction=local, candidate=candidate,
                      controls={str(i):fits_all[i] for i in control_ids}, injections=planted,
                      reference_only=describe_reference(deep[plane], wref, predicted),
                      candidate_motion_gain=motion_gain(candidate),
                      control_counts_at_least_candidate=dict(
                          forecast=sum(fits_all[i]["forecast"]["score"]>=candidate["forecast"]["score"] for i in control_ids),
                          moving=sum(fits_all[i]["free"]["score"]>=candidate["free"]["score"] for i in control_ids),
                          motion_gain=sum(motion_gain(fits_all[i])>=motion_gain(candidate) for i in control_ids)))
        out["filters"][band] = result
        if plot and band == "R":
            fitted = np.array(candidate["free"]["position"]) + times[:,None]*candidate["free"]["velocity"]
            plot_red(data, weights, predicted, fitted, stamps)
        print(band, "components", local, flush=True)
        print(band, "controls", len(control_ids),
              "max fixed-forecast", max(fits_all[i]["forecast"]["score"] for i in control_ids), flush=True)
    (HERE / "deep-reference.json").write_text(
        json.dumps(out, indent=2, default=lambda n: n.item(), allow_nan=False)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), plot="--plot" in sys.argv[3:])
