"""Compare both forecast positions with the straight edges of each HSC detector."""
import csv
import gzip
import sys
from math import cos, hypot, radians

def margin(row, ra, dec):
    corners = [((float(row[c+'cra'])-ra)*cos(radians(dec))*3600,
                (float(row[c+'cdec'])-dec)*3600) for c in ('ll','ul','ur','lr')]
    distances = [(x*v-y*u)/hypot(x-u,y-v)
                 for (x,y),(u,v) in zip(corners, corners[1:]+corners[:1])]
    return max(min(distances),-max(distances))

with gzip.open(sys.argv[1], 'rt') as stream:
    frames = list(csv.DictReader(line.removeprefix('# ') for line in stream))
out = csv.writer(sys.stdout, lineterminator='\n')
out.writerow(['visit','ccd','frame_id','utcobs','band','exptime','seeing','all_margin_arcsec','no_2021_margin_arcsec'])
with open('predictions.csv') as stream:
    for r in csv.DictReader(stream):
        visit = int(r['archive_id'][4:-2])
        candidates = [f for f in frames if int(f['visit']) == visit]
        def score(f, key='all'):
            return margin(f,float(r[key+'_ra_deg']),float(r[key+'_dec_deg']))
        best = max(candidates,key=score)
        out.writerow(list(best.values())[:7]+[round(score(best,k),2) for k in ('all','no_2021')])
