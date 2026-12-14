"""Estimate the footprint of missing Subaru CCD 9 from neighboring detectors.

Run python missing.py frames.csv.gz > missing.csv from this directory.
The short axis runs from the southern LL–UL edge (0) to the northern
LR–UR edge (1) in the frame catalog. Raw amplifier order needs a separate
check. Fractions outside the detector extrapolate the corner geometry.
"""
import csv
import gzip
import sys
from pathlib import Path

import numpy as np


def footprints(c):
    # CCD 9 sits beside 8 and below 15. Extrapolate from two independent
    # directions, then mirror CCD 4 about two estimates of the camera axis.
    yield 'row_step', c[8] + c[15] - c[14]
    yield 'column_step', 2 * c[15] - c[21]
    for left, right in ((10, 15), (5, 8)):
        # An east-west reflection interchanges LL with UL and LR with UR.
        offset = (c[4] - c[left])[[1, 0, 3, 2]] * [-1, 1]
        yield f'mirror_{left}_{right}', c[right] + offset


def locate(corners, ra, dec):
    # Work in arcseconds relative to the predicted position.
    pts = (corners - [ra, dec]) * [3600 * np.cos(np.radians(dec)), 3600]
    edges = np.roll(pts, -1, axis=0) - pts
    distances = (pts[:, 0] * edges[:, 1] - pts[:, 1] * edges[:, 0])
    margin = min(distances / np.linalg.norm(edges, axis=1))

    # Invert a bilinear map of the unit square onto the four corners.
    ll, ul, ur, lr = pts
    a, b, twist = lr - ll, ul - ll, ll - ul + ur - lr
    s = t = 0.5
    for _ in range(5):
        residual = ll + s*a + t*b + s*t*twist
        ds, dt = np.linalg.solve(np.column_stack((a + t*twist, b + s*twist)), residual)
        s, t = s - ds, t - dt
    return round(margin, 2), round(s, 4), round(t, 4)


def main(path):
    visits = {}
    with gzip.open(path, 'rt') as stream:
        for row in csv.DictReader(line.removeprefix('# ') for line in stream):
            chips = visits.setdefault(int(row['visit']), {})
            chips[int(row['ccd'])] = np.array([
                [float(row[k+'cra']), float(row[k+'cdec'])] for k in ('ll','ul','ur','lr')
            ])
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['visit', 'seconds', 'estimate', 'branch', 'margin_arcsec',
                  'south_to_north_fraction', 'west_to_east_fraction'])
    with Path(__file__).with_name('predictions.csv').open() as stream:
        for row in csv.DictReader(stream):
            visit = int(row['archive_id'][4:-2])
            chips = visits[visit]
            assert set(range(104)) - chips.keys() == {9}
            for name, corners in footprints(chips):
                for branch in ('all', 'no_2021'):
                    ra = float(row[branch + '_ra_deg'])
                    dec = float(row[branch + '_dec_deg'])
                    out.writerow([visit, row['seconds'], name, branch, *locate(corners, ra, dec)])


if __name__ == '__main__':
    main(sys.argv[1])
