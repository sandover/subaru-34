"""Parse the MPC Isolated Tracklet File and sweep it against the
Subaru 34 ephemeris.

Stages:
  parse  -> itf_obs.npz   (designation, mjd_utc, ra_deg, dec_deg, obscode)
  sweep  -> itf_hits.csv  (every observation within 900 arcsec of the
                           geocentric prediction, plus two offset controls)
          -> itf_groups.csv (hits grouped by tracklet with quality stats)

Parser is validated against the 14 Subaru records in ../data/subaru.json /
../data/positions.csv before the sweep runs.
"""

import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
from ephemeris import Ephemeris  # noqa: E402

COARSE_RADIUS = 900.0  # arcsec
CONTROLS = [(2.0, 0.0), (0.0, -2.0)]  # (dra_deg, ddec_deg) background controls


def _to_float(block):
    """(n, w) uint8 block -> float array; blanks/garbage become NaN."""
    s = block.copy().view(f"S{block.shape[1]}").ravel().astype("U")
    s = np.char.strip(s)
    s[s == ""] = "nan"
    try:
        return s.astype(float)
    except ValueError:
        out = np.full(len(s), np.nan)
        for i, v in enumerate(s):
            try:
                out[i] = float(v)
            except ValueError:
                pass
        return out


def _mjd(year, month, dayf):
    """Gregorian Y/M/dayfloat -> MJD (vectorized Fliegel-Van Flandern)."""
    y = year.astype(np.int64)
    m = month.astype(np.int64)
    d = np.floor(dayf).astype(np.int64)
    frac = dayf - d
    a = (14 - m) // 12
    y2 = y + 4800 - a
    m2 = m + 12 * a - 3
    jdn = (d + (153 * m2 + 2) // 5 + 365 * y2 + y2 // 4 - y2 // 100
           + y2 // 400 - 32045)
    return jdn - 0.5 + frac - 2400000.5


def parse_itf(path):
    raw = np.frombuffer(path.read_bytes(), dtype=np.uint8)
    n = raw.size // 81
    raw = raw[: n * 81].reshape(n, 81)[:, :80]
    year = _to_float(raw[:, 15:19])
    month = _to_float(raw[:, 20:22])
    dayf = _to_float(raw[:, 23:32])
    bad_date = np.isnan(year) | np.isnan(month) | np.isnan(dayf)
    mjd = _mjd(np.nan_to_num(year), np.nan_to_num(month),
               np.nan_to_num(dayf))
    mjd[bad_date] = np.nan
    rah = _to_float(raw[:, 32:34])
    ram = _to_float(raw[:, 35:37])
    ras = _to_float(raw[:, 38:44])
    ra = 15.0 * (rah + ram / 60.0 + ras / 3600.0)
    sign = np.where(raw[:, 44] == ord("-"), -1.0, 1.0)
    decd = _to_float(raw[:, 45:47])
    decm = _to_float(raw[:, 48:50])
    decs = _to_float(raw[:, 51:56])
    dec = sign * (decd + decm / 60.0 + decs / 3600.0)
    desig = raw[:, 0:12].copy().view("S12").ravel().astype("U12")
    desig = np.char.strip(desig)
    obscode = raw[:, 77:80].copy().view("S3").ravel().astype("U3")
    ok = ~(np.isnan(mjd) | np.isnan(ra) | np.isnan(dec))
    return dict(desig=desig, mjd=mjd, ra=ra, dec=dec, obscode=obscode,
                ok=ok, n_total=n)


def validate_parser(obs):
    rows = list(csv.DictReader((HERE.parent / "data" / "positions.csv").open()))
    worst = 0.0
    checked = 0
    for r in rows:
        if not r["id"].startswith("H"):
            continue
        desig = r["id"].split("-")[0]
        sel = np.where(obs["desig"] == desig)[0]
        assert len(sel) >= 1, desig
        dmjd = np.abs(obs["mjd"][sel] - float(r["mjd_utc"]))
        j = sel[int(np.argmin(dmjd))]
        assert dmjd.min() < 1e-6, (desig, dmjd.min())
        dra = (obs["ra"][j] - float(r["ra_deg"])) * 3600.0
        ddec = (obs["dec"][j] - float(r["dec_deg"])) * 3600.0
        worst = max(worst, abs(dra), abs(ddec))
        checked += 1
    print(f"parser validation: {checked} Subaru positions reproduced, "
          f"worst coordinate difference {worst:.4f} arcsec")
    assert worst < 0.05, "parser does not reproduce known positions"


def separations(eph, mjd_utc, ra, dec, dra_off=0.0, ddec_off=0.0):
    mjd_tdb = mjd_utc + 69.184 / 86400.0
    pra, pdec = eph.predict_radec(mjd_tdb)
    pra = pra + dra_off
    pdec = pdec + ddec_off
    dra = (ra - pra + 180.0) % 360.0 - 180.0
    dra *= np.cos(np.radians(dec))
    ddec = dec - pdec
    return 3600.0 * np.hypot(dra, ddec), pra, pdec


def main():
    npz = HERE / "itf_obs.npz"
    if npz.exists():
        z = np.load(npz, allow_pickle=False)
        obs = {k: z[k] for k in z.files}
        obs["n_total"] = int(z["n_total"])
        print(f"loaded cached parse: {len(obs['mjd'])} rows")
    else:
        obs = parse_itf(HERE / "itf.txt")
        np.savez_compressed(
            npz, desig=obs["desig"], mjd=obs["mjd"], ra=obs["ra"],
            dec=obs["dec"], obscode=obs["obscode"], ok=obs["ok"],
            n_total=obs["n_total"])
        print(f"parsed {obs['n_total']} lines")
    bad = int((~obs["ok"]).sum())
    print(f"unparseable coordinate rows: {bad}")
    validate_parser({k: obs[k] for k in ("desig", "mjd", "ra", "dec")})

    inrange = obs["ok"] & (obs["mjd"] >= 43850.0) & (obs["mjd"] <= 61380.0)
    print(f"rows inside ephemeris range (MJD 43850-61380): {int(inrange.sum())}"
          f" of {obs['n_total']}")
    idx = np.where(inrange)[0]
    eph = Ephemeris()
    sep, pra, pdec = separations(eph, obs["mjd"][idx], obs["ra"][idx],
                                 obs["dec"][idx])
    hit = sep < COARSE_RADIUS
    print(f"coarse hits within {COARSE_RADIUS:.0f} arcsec: {int(hit.sum())}")
    ctrl_counts = []
    for dra_off, ddec_off in CONTROLS:
        csep, _, _ = separations(eph, obs["mjd"][idx], obs["ra"][idx],
                                 obs["dec"][idx], dra_off, ddec_off)
        ctrl_counts.append(int((csep < COARSE_RADIUS).sum()))
        print(f"control offset ({dra_off:+.0f}, {ddec_off:+.0f}) deg hits: "
              f"{ctrl_counts[-1]}")

    hidx = idx[hit]
    with (HERE / "itf_hits.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["desig", "obscode", "mjd_utc", "ra_deg", "dec_deg",
                    "pred_ra_deg", "pred_dec_deg", "sep_arcsec"])
        for j, s, pr, pd in zip(hidx, sep[hit], pra[hit], pdec[hit]):
            w.writerow([obs["desig"][j], obs["obscode"][j],
                        f"{obs['mjd'][j]:.6f}", f"{obs['ra'][j]:.6f}",
                        f"{obs['dec'][j]:.6f}", f"{pr:.6f}", f"{pd:.6f}",
                        f"{s:.2f}"])

    # ---- group hits into tracklets and grade them ----
    groups = {}
    for j, s in zip(hidx, sep[hit]):
        key = obs["desig"][j] if obs["desig"][j] else \
            f"<blank> {obs['obscode'][j]}"
        groups.setdefault(key, []).append((j, s))
    rows_out = []
    for key, items in groups.items():
        js = np.array([j for j, _ in items])
        ss = np.array([s for _, s in items])
        t = obs["mjd"][js]
        order = np.argsort(t)
        js, ss, t = js[order], ss[order], t[order]
        nights = len(np.unique(np.floor(t + 0.5)))
        span_hr = (t[-1] - t[0]) * 24.0
        rate_obs = rate_pred = pa_diff = np.nan
        if len(js) >= 2 and span_hr > 0.05:
            dra_o = (obs["ra"][js[-1]] - obs["ra"][js[0]]) * \
                np.cos(np.radians(obs["dec"][js[0]])) * 3600.0
            ddec_o = (obs["dec"][js[-1]] - obs["dec"][js[0]]) * 3600.0
            dt_hr = span_hr
            rate_obs = np.hypot(dra_o, ddec_o) / dt_hr
            pra2, pdec2 = eph.predict_radec(
                np.array([t[0], t[-1]]) + 69.184 / 86400.0)
            dra_p = (pra2[1] - pra2[0]) * np.cos(np.radians(pdec2[0])) * 3600.0
            ddec_p = (pdec2[1] - pdec2[0]) * 3600.0
            rate_pred = np.hypot(dra_p, ddec_p) / dt_hr
            pa_o = np.degrees(np.arctan2(dra_o, ddec_o))
            pa_p = np.degrees(np.arctan2(dra_p, ddec_p))
            pa_diff = abs((pa_o - pa_p + 180.0) % 360.0 - 180.0)
        rows_out.append(dict(
            desig=key, n_obs=len(js), nights=nights,
            obscodes=" ".join(sorted(set(obs["obscode"][js]))),
            mjd_first=float(t[0]), mjd_last=float(t[-1]),
            span_hr=float(span_hr), max_sep=float(ss.max()),
            mean_sep=float(ss.mean()), rate_obs=rate_obs,
            rate_pred=rate_pred, pa_diff_deg=pa_diff))
    rows_out.sort(key=lambda r: (r["max_sep"]))
    with (HERE / "itf_groups.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()))
        w.writeheader()
        w.writerows(rows_out)
    print(f"tracklet groups among hits: {len(rows_out)}")
    print("tightest 15 groups by max separation:")
    for r in rows_out[:15]:
        print(f"  {r['desig']:14s} n={r['n_obs']} nights={r['nights']} "
              f"maxsep={r['max_sep']:8.2f}\" span={r['span_hr']:7.2f}h "
              f"mjd {r['mjd_first']:.2f} obs={r['obscodes']}")


if __name__ == "__main__":
    main()
