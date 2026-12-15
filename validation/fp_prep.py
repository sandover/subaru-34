#!/usr/bin/env python3
"""False-positive test, prep (vectorized): build the COIAS/T09 tracklet
pool from the ITF sweep data (itf_obs.npz), save it to fp_pool.npz, then
count how many configuration-matched quadruples the pool contains.

Pool: ITF observations with obscode T09 and an H-designation (COIAS),
parseable RA/Dec. A tracklet = one designation on one UTC night
(int(MJD)). Configuration match (the real linkage's geometry, from
data/positions.csv): slots at dt = +6.97, +7.98, +419.78 d from the
anchor tracklet, at sky offsets (dra*, ddec) = (-0.0577, -0.0207),
(-0.0672, -0.0242), (+0.5149, +0.1401) deg. Windows: |dt - dt_slot| <=
2 d and sky distance to the slot position <= 0.30 deg.
"""
import numpy as np

SLOTS = [(6.97, -0.0577, -0.0207), (7.98, -0.0672, -0.0242),
         (419.78, 0.5149, 0.1401)]
TOL_T = 2.0
TOL_SKY = 0.30


def unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r),
                     np.sin(d)], -1)


def main():
    z = np.load('itf_obs.npz')
    desig, mjd, ra, dec, obscode, ok = (z[k] for k in
                                        ('desig', 'mjd', 'ra', 'dec',
                                         'obscode', 'ok'))
    mask = ok & (obscode == 'T09') & np.char.startswith(desig, 'H')
    idx = np.where(mask)[0]
    print(f'T09+H observations: {len(idx)}', flush=True)
    d = desig[idx]
    night = mjd[idx].astype(int)
    # factorize (designation, night) -> tracklet id
    duniq, dcode = np.unique(d, return_inverse=True)
    key = dcode.astype(np.int64) * 100000 + (night - 40000)
    _, tid = np.unique(key, return_inverse=True)
    ntrk = tid.max() + 1
    print(f'tracklets: {ntrk}', flush=True)
    # per-tracklet aggregates (vectorized)
    U = unit(ra[idx], dec[idx])
    sums = np.zeros((ntrk, 3))
    for k in range(3):
        sums[:, k] = np.bincount(tid, weights=U[:, k], minlength=ntrk)
    cnt = np.bincount(tid, minlength=ntrk)
    Umean = sums / np.linalg.norm(sums, axis=1, keepdims=True)
    mjd_mean = np.bincount(tid, weights=mjd[idx], minlength=ntrk) / cnt
    mjd0 = np.full(ntrk, 1e9)
    np.minimum.at(mjd0, tid, mjd[idx])
    # one representative (desig, night) per tracklet: first file row
    pos = np.arange(len(idx))
    order = np.lexsort((pos, tid))
    first = np.empty(ntrk, dtype=np.int64)
    for t_, p_ in zip(tid[order][::-1], pos[order][::-1]):
        first[t_] = p_
    trk_desig = d[first]
    trk_night = night[first]
    # obs row indices (into itf_obs arrays) per tracklet
    obs_idx = [None] * ntrk
    sorted_pos = np.argsort(tid, kind='stable')
    bounds = np.searchsorted(tid[sorted_pos], np.arange(ntrk + 1))
    for t_ in range(ntrk):
        obs_idx[t_] = idx[sorted_pos[bounds[t_]:bounds[t_ + 1]]]
    np.savez('fp_pool.npz', desig=trk_desig, night=trk_night,
             mjd_mean=mjd_mean, mjd0=mjd0, n=cnt, u=Umean,
             obs_idx=np.array(obs_idx, dtype=object),
             slots=np.array(SLOTS))
    print(f'pool saved: {ntrk} tracklets, epochs MJD '
          f'{mjd_mean.min():.0f}..{mjd_mean.max():.0f}, n_obs median '
          f'{np.median(cnt):.0f} mean {cnt.mean():.2f}, '
          f'frac n>=2: {(cnt >= 2).mean():.3f}', flush=True)

    # ---- quadruple counting with time-sliced candidate search ----
    order_m = np.argsort(mjd_mean)
    Ms = mjd_mean[order_m]
    Us = Umean[order_m]
    cos_tol = np.cos(np.radians(TOL_SKY))
    total = 0
    distinct = 0
    duplicates = 0
    anchors_with = 0
    per_anchor = np.zeros(ntrk, dtype=np.int64)
    slot_counts = np.zeros((ntrk, 3), dtype=np.int64)
    for i in range(ntrk):
        ra_a = np.degrees(np.arctan2(Umean[i, 1], Umean[i, 0])) % 360
        dec_a = np.degrees(np.arcsin(Umean[i, 2]))
        counts = []
        slots = []
        for (dt, dra, ddec) in SLOTS:
            lo = np.searchsorted(Ms, mjd_mean[i] + dt - TOL_T)
            hi = np.searchsorted(Ms, mjd_mean[i] + dt + TOL_T)
            if hi <= lo:
                counts.append(0)
                slots.append([])
                continue
            ra_s = ra_a + dra / np.cos(np.radians(dec_a))
            dec_s = dec_a + ddec
            us = unit(np.array([ra_s]), np.array([dec_s]))[0]
            dots = Us[lo:hi] @ us
            # the anchor cannot fall in its own +7d/+420d slices
            slots.append(order_m[lo:hi][dots >= cos_tol])
            counts.append(len(slots[-1]))
        q = counts[0] * counts[1] * counts[2]
        per_anchor[i] = q
        slot_counts[i] = counts
        total += q
        if q:
            # Only the two early windows overlap. Remove all same-night pairs.
            nights, sizes = np.unique(trk_night[slots[0]], return_counts=True)
            excluded = sum(int(n)*int(np.sum(trk_night[slots[1]] == day))
                           for day,n in zip(nights,sizes))
            distinct += q - excluded * counts[2]
            overlap = np.intersect1d(slots[0], slots[1])
            _, size = np.unique(trk_night[overlap], return_counts=True)
            duplicates += int((len(overlap)**2 - size @ size) // 2) * counts[2]
        anchors_with += all(c > 0 for c in counts)
    nz = per_anchor[per_anchor > 0]
    print(f'anchors with >=1 candidate in every slot: {anchors_with} '
          f'of {ntrk}')
    print(f'raw slot products (before rejection): {total}')
    print(f'quadruples per eligible anchor: median {np.median(nz):.0f}, '
          f'mean {nz.mean():.0f}, p90 {np.percentile(nz, 90):.0f}, '
          f'max {nz.max()}')
    print('distinct-night ordered proposals before excluding target:', distinct)
    print('unique sets before excluding target:', distinct - duplicates)
    np.savez('fp_quad_counts.npz', per_anchor=per_anchor, unique_sets=distinct-duplicates,
             slot_counts=slot_counts)


if __name__ == '__main__':
    main()
