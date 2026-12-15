#!/usr/bin/env python3
"""Stage A Monte Carlo: how often does a random configuration-matched
quadruple of COIAS/T09 ITF tracklets admit a bound orbit near 42 au
fitting all its positions within the real linkage's envelope?

Sampling (uniform over quadruples): an anchor tracklet is drawn with
probability proportional to its configuration-matched quadruple count
(fp_prep.py), then one candidate per slot uniformly, all four tracklets
distinct and slots 2/3 on different nights. Windows: |dt - dt_slot| <=
2 d, sky distance to the slot position <= 0.30 deg (fp_prep.py).

Pipeline per trial (identical for the real linkage under --calibrate):
1. fp_screen.ScreenFit: two-body rho_dot scan; best bound, in-band
   (35-50 au) fit recorded.
2. Promotion if that fit's max residual <= 2.0 arcsec: fp_fit.TrialFit
   n-body fits with rho_dot fixed at the screen's three best grid
   values (fp_fit.fit_fixed_rhodot).
3. Success if any n-body fit converges, is bound, lands in 35-50 au,
   and has max residual <= ENVELOPE (0.203 arcsec, the published
   first_21 fit's largest Subaru residual, results/orbit.json).

Every trial is appended as one JSON line to the --out file.
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import fp_fit     # noqa: E402
import fp_screen  # noqa: E402

ENVELOPE = 0.203
PROMOTE = fp_screen.PROMOTE_ARCSEC
REAL_DESIGS = ['H495293', 'H430117', 'H495294', 'H489648']
TOL_T = 2.0
TOL_SKY = 0.30


def unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.array([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r),
                     np.sin(d)])


class Pool:
    def __init__(self, vdir):
        p = np.load(vdir / 'fp_pool.npz', allow_pickle=True)
        self.desig = p['desig']
        self.night = p['night']
        self.mjd_mean = p['mjd_mean']
        self.n = p['n']
        self.u = p['u']
        self.obs_idx = p['obs_idx']
        self.slots = p['slots']
        q = np.load(vdir / 'fp_quad_counts.npz')
        self.per_anchor = q['per_anchor']
        z = np.load(vdir / 'itf_obs.npz')
        self.omjd, self.ora, self.odec = z['mjd'], z['ra'], z['dec']
        self.order = np.argsort(self.mjd_mean)
        self.ms = self.mjd_mean[self.order]
        self.us = self.u[self.order]
        self.cos_tol = np.cos(np.radians(TOL_SKY))

    def slot_candidates(self, i):
        ra_a = np.degrees(np.arctan2(self.u[i, 1], self.u[i, 0])) % 360
        dec_a = np.degrees(np.arcsin(self.u[i, 2]))
        out = []
        for (dt, dra, ddec) in self.slots:
            lo = np.searchsorted(self.ms, self.mjd_mean[i] + dt - TOL_T)
            hi = np.searchsorted(self.ms, self.mjd_mean[i] + dt + TOL_T)
            ra_s = ra_a + dra / np.cos(np.radians(dec_a))
            us = unit(ra_s, dec_a + ddec)
            dots = self.us[lo:hi] @ us
            out.append(self.order[lo:hi][dots >= self.cos_tol])
        return out

    def rows_for(self, tracklets):
        rows, owner = [], []
        for k, ti in enumerate(tracklets):
            oi = self.obs_idx[ti]
            for j in oi:
                rows.append(dict(t=float(self.omjd[j]), station='T09',
                                 radec=[float(self.ora[j]),
                                        float(self.odec[j])]))
                owner.append(k)
        idx = np.argsort([r['t'] for r in rows], kind='stable')
        rows = [rows[j] for j in idx]
        owner = np.array(owner)[idx]
        first = np.where(owner == 0)[0].tolist()
        return rows, first


def run_pipeline(rows, first_rows):
    """Returns a result record dict."""
    rec = dict(n_pos=len(rows), screen_best=None, promoted=False,
               polishes=[], success=False, screen_any=None,
               screen_bound=None)
    sf = fp_screen.ScreenFit(rows)
    best, results = sf.fit(first_rows)
    finite = [r for r in results if r.get('max_resid') is not None]
    if finite:
        r_any = min(finite, key=lambda r: r['max_resid'])
        rec['screen_any'] = dict(max_resid=r_any['max_resid'],
                                 bound=r_any['bound'],
                                 distance=r_any['distance'])
        bnd = [r for r in finite if r['bound']]
        if bnd:
            r_b = min(bnd, key=lambda r: r['max_resid'])
            rec['screen_bound'] = dict(max_resid=r_b['max_resid'],
                                       distance=r_b['distance'],
                                       e=r_b['e'])
    if best is not None:
        rec['screen_best'] = dict(max_resid=best['max_resid'],
                                  distance=best['distance'], e=best['e'],
                                  rho_dot=best['rho_dot'])
    if best is None or best['max_resid'] > PROMOTE:
        return rec
    rec['promoted'] = True
    cands = [r for r in results if r.get('bound') and r.get('distance')
             and fp_fit.DIST_BAND[0] <= r['distance'] <= fp_fit.DIST_BAND[1]]
    cands.sort(key=lambda r: r['max_resid'])
    tf = fp_fit.TrialFit(rows)
    for r in cands[:3]:
        try:
            res = tf.fit_fixed_rhodot(r['params'], r['rho_dot'])
            entry = dict(rho_dot=r['rho_dot'],
                         converged=res['converged'], bound=res['bound'],
                         distance=res['distance'],
                         max_resid=res['max_resid'], e=res['e'])
            entry['success'] = bool(
                res['converged'] and res['bound'] and
                fp_fit.DIST_BAND[0] <= res['distance'] <=
                fp_fit.DIST_BAND[1] and res['max_resid'] <= ENVELOPE)
        except Exception as exc:
            entry = dict(rho_dot=r['rho_dot'], converged=False,
                         success=False,
                         reason=f'{type(exc).__name__}: {exc}')
        rec['polishes'].append(entry)
        if entry['success']:
            rec['success'] = True
            break
    return rec


def calibrate(pool):
    tracklets = []
    for d in REAL_DESIGS:
        hits = np.where(pool.desig == d)[0]
        assert len(hits) == 1, (d, hits)
        tracklets.append(int(hits[0]))
    rows, first = pool.rows_for(tracklets)
    t0 = time.time()
    rec = run_pipeline(rows, first)
    rec['wall_s'] = time.time() - t0
    print(json.dumps(rec, indent=1, default=str))
    print('CALIBRATION', 'PASS' if rec['success'] else 'FAIL')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--trials', type=int, default=600)
    ap.add_argument('--seed', type=int, default=20261214)
    ap.add_argument('--out', default='fp_mc_results.jsonl')
    ap.add_argument('--calibrate', action='store_true')
    args = ap.parse_args()
    vdir = Path(__file__).parent
    pool = Pool(vdir)
    if args.calibrate:
        calibrate(pool)
        return
    rng = np.random.default_rng(args.seed)
    eligible = np.where(pool.per_anchor > 0)[0]
    weights = pool.per_anchor[eligible].astype(float)
    weights /= weights.sum()
    done = 0
    attempts = 0
    with open(vdir / args.out, 'a') as fh:
        while done < args.trials:
            attempts += 1
            ai = int(rng.choice(eligible, p=weights))
            cands = pool.slot_candidates(ai)
            if any(len(c) == 0 for c in cands):
                continue
            picks = []
            used = {ai}
            ok = True
            for k in range(3):
                avail = [c for c in cands[k] if int(c) not in used]
                if k == 1 and picks:
                    avail = [c for c in avail
                             if pool.night[c] != pool.night[picks[0]]]
                if not avail:
                    ok = False
                    break
                pick = int(rng.choice(avail))
                picks.append(pick)
                used.add(pick)
            if not ok:
                continue
            tracklets = [ai] + picks
            desigs = [str(pool.desig[t]) for t in tracklets]
            if sorted(desigs) == sorted(REAL_DESIGS):
                continue  # the real linkage is not a null trial
            rows, first = pool.rows_for(tracklets)
            t0 = time.time()
            try:
                rec = run_pipeline(rows, first)
            except Exception as exc:
                rec = dict(n_pos=len(rows), success=False, promoted=False,
                           screen_best=None, polishes=[],
                           error=f'{type(exc).__name__}: {exc}')
            rec.update(trial=done, tracklets=desigs,
                       wall_s=round(time.time() - t0, 2))
            fh.write(json.dumps(rec, default=str) + '\n')
            fh.flush()
            done += 1
            if done % 25 == 0:
                print(f'{done}/{args.trials} trials '
                      f'({attempts} draws)', flush=True)
    print(f'done: {done} trials, {attempts} draws')


if __name__ == '__main__':
    main()
