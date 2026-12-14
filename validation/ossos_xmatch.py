#!/usr/bin/env python3
"""Cross-match Subaru 34 against the OSSOS VII ensemble catalog
(Bannister et al. 2018, ApJS 236:18), using the CDS-format Table 3 files
shipped in the arXiv:1805.11740 supplementary materials
(Ensemble.CDS, 1148 rows; Uncharacterized.CDS, 109 rows).

Elements are J2000 ecliptic BARYCENTRIC Keplerian (a, e, i, Omega, omega)
with tperi = MJD of perihelion passage. Mean anomaly at epoch t:
M = n (t - tperi), n = 0.9856076686 / a^1.5 deg/day.
Two-body propagation in the barycentric frame; observer = Earth's
barycentric position (astropy builtin ephemeris); light-time iterated.
Method validated against each object's tabulated discovery position.
"""
import sys
import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric

sys.path.insert(0, '.')
from mpcorb_xmatch import elements_to_ecliptic, ecl_to_eq, sep_arcsec, TARGETS

C_AU_DAY = 173.14463267424034
DL = 'downloads/Supplementary_Materials/Table 3 TNO tables/'


ENS = dict(obj=(15, 24), mpc=(238, 245), a=(94, 104), e=(113, 121),
           i=(131, 138), Om=(146, 153), om=(163, 170), tp=(180, 190),
           ra=(202, 209), dec=(210, 217), jd=(218, 231))
UNC = dict(obj=(17, 27), mpc=(260, 267), a=(107, 118), e=(130, 139),
           i=(150, 157), Om=(166, 174), om=(183, 191), tp=(202, 212),
           ra=(224, 231), dec=(232, 239), jd=(240, 253))


def parse_cds(path, off=ENS):
    rows = []
    with open(path, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            line = line.rstrip('\n')
            if len(line) < off['mpc'][1]:
                continue
            try:
                vals = {k: float(line[s:e]) for k, (s, e) in off.items()
                        if k not in ('obj', 'mpc')}
            except ValueError:
                continue
            rows.append(dict(obj=line[off['obj'][0]:off['obj'][1]].strip(),
                             mpc=line[off['mpc'][0]:off['mpc'][1]].strip(),
                             a=vals['a'], e=vals['e'], i=vals['i'],
                             Om=vals['Om'], om=vals['om'], tperi=vals['tp'],
                             ra_disc=vals['ra'], dec_disc=vals['dec'],
                             jd_disc=vals['jd']))
    return rows


def predict(rows, mjd_utc):
    a = np.array([r['a'] for r in rows]); e = np.array([r['e'] for r in rows])
    inc = np.array([r['i'] for r in rows]); Om = np.array([r['Om'] for r in rows])
    om = np.array([r['om'] for r in rows]); tp = np.array([r['tperi'] for r in rows])
    n = 0.9856076686 / a ** 1.5  # deg/day
    t = Time(mjd_utc, format='mjd', scale='utc').tdb
    earth = get_body_barycentric('earth', t, ephemeris='builtin')
    re = np.array([earth.x.value, earth.y.value, earth.z.value])  # au, equatorial
    mjd = mjd_utc
    for _ in range(3):
        M = (n * (mjd - tp)) % 360.0
        pos_ecl, _ = elements_to_ecliptic(a, e, inc, Om, om, M)
        pos = ecl_to_eq(pos_ecl)  # barycentric equatorial, au
        rho_vec = pos - re
        rho = np.linalg.norm(rho_vec, axis=-1)
        mjd = mjd_utc - rho / C_AU_DAY
    ra = np.degrees(np.arctan2(rho_vec[..., 1], rho_vec[..., 0])) % 360.0
    dec = np.degrees(np.arcsin(rho_vec[..., 2] / rho))
    return ra, dec


def main():
    rows = parse_cds(DL + 'Ensemble.CDS')
    unc = parse_cds(DL + 'Uncharacterized.CDS', off=UNC)
    print(f'Ensemble.CDS parsed: {len(rows)} rows; '
          f'Uncharacterized.CDS parsed: {len(unc)} rows')
    seen = {r['obj'] for r in rows}
    extra = [r for r in unc if r['obj'] not in seen]
    print(f'uncharacterized rows not already in ensemble: {len(extra)}')
    rows = rows + extra

    # validation: propagate to each object's own discovery epoch
    jd = np.array([r['jd_disc'] for r in rows])
    ra_d = np.array([r['ra_disc'] for r in rows])
    dec_d = np.array([r['dec_disc'] for r in rows])
    offs = []
    for k in range(0, len(rows), 200):  # chunked: one epoch per object
        chunk = rows[k:k + 200]
        o = []
        for r in chunk:
            ra, dec = predict([r], r['jd_disc'] - 2400000.5)
            o.append(sep_arcsec(ra[0], dec[0], r['ra_disc'], r['dec_disc']))
        offs.extend(o)
    offs = np.array(offs)
    print(f'discovery-position check: median {np.median(offs):.2f} arcsec, '
          f'90th pct {np.percentile(offs, 90):.2f}, max {offs.max():.2f}')

    print('\nper-epoch closest OSSOS-catalog objects to Subaru 34:')
    allseps = []
    for (mjd, tra, tdec) in TARGETS:
        ra, dec = predict(rows, mjd)
        s = sep_arcsec(ra, dec, tra, tdec)
        allseps.append(s)
        idx = np.argsort(s)[:3]
        for j in idx:
            print(f'  MJD {mjd:.2f}: {rows[j]["obj"]:>10s} MPC {rows[j]["mpc"]:>8s}'
                  f'  sep {s[j]:9.1f} arcsec  (a={rows[j]["a"]:.1f}, e={rows[j]["e"]:.2f})')
    S = np.stack(allseps, axis=1)
    surv = np.where((S < 7200).all(axis=1))[0]
    print(f'\nobjects within 2 deg at ALL three epochs: {len(surv)}')
    for j in surv:
        print(f'  {rows[j]["obj"]} MPC {rows[j]["mpc"]}: seps {S[j]} arcsec')
    np.savez('ossos_seps.npz', seps=S,
             objs=np.array([r['obj'] for r in rows]),
             mpcs=np.array([r['mpc'] for r in rows]))


if __name__ == '__main__':
    main()
