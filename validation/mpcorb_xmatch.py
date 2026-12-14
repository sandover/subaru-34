"""Cross-match the Subaru 34 candidate against the MPC orbit database
(MPCORB.DAT, downloaded 2026-12-14).

Stage A: two-body (Kepler) propagation of every designated object's
elements to 2015-07-22.58 (mid Subaru arc); keep < 2 deg.
Stage B: same at 2012-07-18.49 and 2019-09-04.31; keep < 2 deg at both.
Stage C: full n-body refinement of survivors (same force model as
orbit.py) against all 25 published positions.
"""

import csv
import gzip
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
from ephemeris import Ephemeris, _MASSES, _inv_sq, MU  # noqa: E402

EPS = np.radians(23.43928)  # J2000 obliquity
TARGETS = [  # (mjd_utc, ra_deg, dec_deg) candidate observed positions
    (56126.48546, 349.07359, -1.84825),   # C1 2012-07-18
    (57225.57918, 352.66492, -0.58236),   # H430117-6 2015-07-22
    (58730.30748, 357.25786, 1.00275),    # D3 2019-09-04
]


def _to_float(block):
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


def _packed_mjd(s):
    """Packed epoch like 'K26CE' -> MJD (TT)."""
    cent = {"I": 18, "J": 19, "K": 20}
    def dig(ch):
        return int(ch) if ch.isdigit() else ord(ch) - ord("A") + 10
    out = np.empty(len(s))
    for i, v in enumerate(s):
        y = cent[v[0]] * 100 + int(v[1:3])
        mo = dig(v[3])
        d = dig(v[4])
        # JD for calendar date (noon-based JDN), epoch is 0h TT of that date
        a = (14 - mo) // 12
        y2 = y + 4800 - a
        m2 = mo + 12 * a - 3
        jdn = (d + (153 * m2 + 2) // 5 + 365 * y2 + y2 // 4 - y2 // 100
               + y2 // 400 - 32045)
        out[i] = jdn - 0.5 - 2400000.5
    return out


def load_mpcorb(path):
    raw_lines = []
    with gzip.open(path, "rb") as fh:
        started = False
        for line in fh:
            if not started:
                if line.startswith(b"-----"):
                    started = True
                continue
            if len(line.strip()) > 100:
                raw_lines.append(line.rstrip(b"\n"))
    width = max(len(l) for l in raw_lines)
    arr = np.zeros((len(raw_lines), width), dtype=np.uint8)
    for i, l in enumerate(raw_lines):
        arr[i, : len(l)] = np.frombuffer(l, dtype=np.uint8)
    d = {}
    d["packed"] = arr[:, 0:7].copy().view("S7").ravel().astype("U7")
    d["packed"] = np.char.strip(d["packed"])
    d["readable"] = arr[:, 166:194].copy().view("S28").ravel().astype("U28")
    d["readable"] = np.char.strip(d["readable"])
    epoch_s = arr[:, 20:25].copy().view("S5").ravel().astype("U5")
    d["epoch_mjd"] = _packed_mjd(epoch_s)
    # Fields are right-justified; token end columns measured across
    # 200k lines of the 2026-12-14 file: epoch 25, M 35, omega 46,
    # Omega 57, i 68, e 79, n 91, a 103, H 13 (1-based). Cross-checked
    # against (1) Ceres and (134340) Pluto values.
    d["M"] = _to_float(arr[:, 26:35])
    d["omega"] = _to_float(arr[:, 37:46])
    d["Omega"] = _to_float(arr[:, 48:57])
    d["inc"] = _to_float(arr[:, 59:68])
    d["e"] = _to_float(arr[:, 70:79])
    d["n"] = _to_float(arr[:, 80:91])
    d["a"] = _to_float(arr[:, 92:103])
    d["H"] = _to_float(arr[:, 8:13])
    return d


def kepler_E(M, e):
    M = np.radians(M % 360.0)
    E = M + e * np.sin(M)
    for _ in range(12):
        f = E - e * np.sin(E) - M
        E = E - f / (1.0 - e * np.cos(E))
    return E


def elements_to_ecliptic(a, e, inc, Omega, omega, M):
    """Heliocentric ecliptic position (au) and velocity (au/day)."""
    E = kepler_E(M, e)
    cosE, sinE = np.cos(E), np.sin(E)
    x_p = a * (cosE - e)
    y_p = a * np.sqrt(1 - e * e) * sinE
    r = a * (1 - e * cosE)
    # velocity in perifocal frame (au/day):
    vx_p = -np.sqrt(MU * a) / r * sinE
    vy_p = np.sqrt(MU * a) / r * np.sqrt(1 - e * e) * cosE
    ci, si = np.cos(np.radians(inc)), np.sin(np.radians(inc))
    cO, sO = np.cos(np.radians(Omega)), np.sin(np.radians(Omega))
    co, so = np.cos(np.radians(omega)), np.sin(np.radians(omega))
    # rotation perifocal -> ecliptic
    R11 = cO * co - sO * so * ci
    R12 = -cO * so - sO * co * ci
    R21 = sO * co + cO * so * ci
    R22 = -sO * so + cO * co * ci
    R31 = so * si
    R32 = co * si
    x = R11 * x_p + R12 * y_p
    y = R21 * x_p + R22 * y_p
    z = R31 * x_p + R32 * y_p
    vx = R11 * vx_p + R12 * vy_p
    vy = R21 * vx_p + R22 * vy_p
    vz = R31 * vx_p + R32 * vy_p
    return np.stack([x, y, z], axis=-1), np.stack([vx, vy, vz], axis=-1)


def ecl_to_eq(v):
    x, y, z = v[..., 0], v[..., 1], v[..., 2]
    return np.stack([x, y * np.cos(EPS) - z * np.sin(EPS),
                     y * np.sin(EPS) + z * np.cos(EPS)], axis=-1)


def predict_all(d, eph, mjd_utc):
    """Two-body geocentric RA/Dec (deg) for all objects at one epoch."""
    mjd = mjd_utc + 69.184 / 86400.0  # ~TT
    dt = mjd - d["epoch_mjd"]
    M = d["M"] + d["n"] * dt
    pos, _ = elements_to_ecliptic(d["a"], d["e"], d["inc"], d["Omega"],
                                  d["omega"], M)
    pos = ecl_to_eq(pos)
    earth = eph.earth_pos(np.array([mjd]))[0]
    rel = pos - earth
    # one light-time iteration: shift M by -n * range/c
    dist = np.linalg.norm(rel, axis=-1)
    M2 = M - d["n"] * dist / 173.14463267
    pos2, _ = elements_to_ecliptic(d["a"], d["e"], d["inc"], d["Omega"],
                                   d["omega"], M2)
    rel = ecl_to_eq(pos2) - earth
    dist = np.linalg.norm(rel, axis=-1, keepdims=True)
    u = rel / dist
    ra = np.degrees(np.arctan2(u[:, 1], u[:, 0])) % 360.0
    dec = np.degrees(np.arcsin(u[:, 2]))
    return ra, dec


def sep_arcsec(ra1, dec1, ra2, dec2):
    dra = (ra1 - ra2 + 180.0) % 360.0 - 180.0
    dra = dra * np.cos(np.radians(dec2))
    return 3600.0 * np.hypot(dra, dec1 - dec2)


def main():
    d = load_mpcorb(HERE / "downloads" / "MPCORB.DAT.gz")
    n_all = len(d["a"])
    ok = ~np.isnan(d["a"]) & (d["e"] < 1.0)
    print(f"MPCORB objects parsed: {n_all}, with elliptic elements: "
          f"{int(ok.sum())}")
    # sanity: a vs n consistency and Pluto
    pred_n = 0.9856076686 / d["a"] ** 1.5
    good = ok & (np.abs(pred_n - d["n"]) / d["n"] < 1e-3)
    print(f"a/n consistency check passes for {int(good.sum())} objects")
    pl = np.where(np.char.find(d["readable"], "Pluto") >= 0)[0]
    for i in pl[:3]:
        print(f"  sanity: {d['readable'][i]} a={d['a'][i]:.3f} "
              f"e={d['e'][i]:.3f} i={d['inc'][i]:.2f}")
    tno = ok & (d["a"] > 30.0)
    print(f"objects with a > 30 au: {int(tno.sum())}")

    eph = Ephemeris()
    keep = ok.copy()
    for ti, (mjd, ra0, dec0) in enumerate(TARGETS):
        ra, dec = predict_all(d, eph, mjd)
        s = sep_arcsec(ra, dec, ra0, dec0)
        d[f"sep{ti}"] = s
        keep &= s < 7200.0
        print(f"target {ti} (MJD {mjd}): {int((s < 7200).sum())} objects "
              f"within 2 deg; cumulative survivors: {int(keep.sum())}")
    surv = np.where(keep)[0]
    rows = []
    for i in surv:
        rows.append(dict(
            packed=d["packed"][i], readable=d["readable"][i],
            H=float(d["H"][i]), a=float(d["a"][i]), e=float(d["e"][i]),
            inc=float(d["inc"][i]), Omega=float(d["Omega"][i]),
            omega=float(d["omega"][i]), M=float(d["M"][i]),
            epoch_mjd=float(d["epoch_mjd"][i]),
            sep_2012=float(d["sep0"][i]), sep_2015=float(d["sep1"][i]),
            sep_2019=float(d["sep2"][i])))
    with (HERE / "mpcorb_stageB.csv").open("w", newline="") as fh:
        if rows:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    print(f"stage B survivors written: {len(rows)}")
    for r in rows:
        print("  ", r["readable"] or r["packed"], "a=", round(r["a"], 2),
              "seps (arcsec):", round(r["sep_2012"]), round(r["sep_2015"]),
              round(r["sep_2019"]))

    # ---- stage C: n-body refinement of survivors ----
    if len(surv) == 0:
        print("stage C: no survivors to refine")
        return
    known = list(csv.DictReader((HERE.parent / "data" / "positions.csv").open()))
    out = []
    for i in surv:
        # state at the object's own element epoch (equatorial)
        pos_e, vel_e = elements_to_ecliptic(
            np.array([d["a"][i]]), np.array([d["e"][i]]),
            np.array([d["inc"][i]]), np.array([d["Omega"][i]]),
            np.array([d["omega"][i]]), np.array([d["M"][i]]))
        state = np.concatenate([ecl_to_eq(pos_e)[0], ecl_to_eq(vel_e)[0]])
        ep0 = float(d["epoch_mjd"][i])  # TT ~ TDB

        def deriv(t, st, _eph=eph, _ep0=ep0):
            # t here is MJD TDB absolute; planet spline wants dt rel. to
            # the candidate epoch stored inside Ephemeris.
            r = st[:3]
            p = _eph._planets(np.array([t - _eph.epoch]))[0]
            force = _MASSES @ (_inv_sq(p - r) - _inv_sq(p))
            return np.concatenate((st[3:], force - MU * _inv_sq(r)))

        seps = []
        for r_ in known:
            tgt = float(r_["mjd_utc"]) + 69.184 / 86400.0
            sol = solve_ivp(deriv, (ep0, tgt), state, method="DOP853",
                            rtol=1e-11, atol=1e-13, dense_output=True)
            st_t = sol.y[:, -1]
            # light-time: one iteration
            earth = eph.earth_pos(np.array([tgt]))[0]
            rel = st_t[:3] - earth
            dist = np.linalg.norm(rel)
            t_emit = tgt - dist / 173.14463267
            sol2 = sol
            st_e = sol2.sol(t_emit) if sol2.sol is not None else st_t
            rel = st_e[:3] - earth
            u = rel / np.linalg.norm(rel)
            ra = np.degrees(np.arctan2(u[1], u[0])) % 360.0
            dec = np.degrees(np.arcsin(u[2]))
            seps.append(float(sep_arcsec(
                np.array([ra]), np.array([dec]),
                float(r_["ra_deg"]), float(r_["dec_deg"]))[0]))
        out.append(dict(readable=d["readable"][i], packed=d["packed"][i],
                        max_sep_all25=max(seps),
                        max_sep_fit21=max(seps[:21]),
                        min_sep=min(seps)))
        print(f"stage C {d['readable'][i] or d['packed'][i]}: "
              f"max sep over 21 fit positions = {max(seps[:21]):.1f} arcsec")
    with (HERE / "mpcorb_stageC.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    main()
