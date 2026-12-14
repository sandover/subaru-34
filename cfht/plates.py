"""Local astrometric solution from Pan-STARRS and detector peaks."""
import json,sys
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree
here=Path(__file__).resolve().parent
read=lambda f:json.loads((here/f).read_text())
cat=np.genfromtxt(here/'ps1.csv',delimiter=',',names=True)
def basis(x):
    u,v=(x/1000).T
    return np.stack([u*0+1,u,v,u*u,u*v,v*v],axis=-1)
def measured(im):
    clip=im[0:4612,32:2080].astype(float)
    smooth=gaussian_filter(clip,1.7)
    high=smooth-gaussian_filter(smooth,8.)
    s=1.4826*np.median(abs(high-np.median(high)))
    y,x=np.where((high>8*s)&(maximum_filter(high,9)==high)&(smooth<42000))
    good=(x>9)&(x<2037)&(y>9)&(y<4601)
    x,y=x[good],y[good]
    v,u=np.mgrid[-5:6,-5:6]
    w=high[y[:,None,None]+v,x[:,None,None]+u].clip(min=0)
    def centroid(a):return (w*a).sum((1,2))/w.sum((1,2))
    return np.column_stack([x+32+centroid(u),y+centroid(v)])
def fit(name,r,folder):
    im,h=fits.getdata(folder/name,1,header=True)
    w=WCS(h)
    center=w.all_world2pix([r['combined']],0)[0]
    mag=cat[r['filter'][0].lower()+'MeanPSFMag']
    use=(mag>16)&(mag<21.7)&(abs(cat['iMeanPSFMag']-cat['iMeanKronMag'])<.23)
    ref=w.all_world2pix(np.c_[cat['raMean'][use],cat['decMean'][use]],0)
    peaks=measured(im)
    tree=cKDTree(peaks)
    near=tree.query_ball_point(ref,230)
    ix=np.repeat(np.arange(len(ref)),list(map(len,near)))
    diff=peaks[np.concatenate(near).astype(int)]-ref[ix]
    bins=np.arange(-232,233,4)
    hist=np.histogram2d(*diff.T,bins=bins)[0]
    shift=bins[np.array(np.unravel_index(gaussian_filter(hist,1.25).argmax(),hist.shape))]+2
    B=basis(ref-center)
    pred=ref+shift
    hold=np.arange(len(ref))%4==0
    for rad,ncol in [(32,3),(13,3),(6,6),(3,6),(2,6),(1.5,6)]:
        dist,i=tree.query(pred)
        idx=(dist<rad)&~hold
        co=np.linalg.lstsq(B[idx,:ncol],(peaks[i]-ref)[idx],rcond=None)[0]
        pred=ref+B[:,:ncol]@co
    dist,i=tree.query(pred)
    checked=hold&(dist<5)
    test=float(np.median(dist[checked])*.187) if checked.any() else None
    def corrected(sky):
        xy=w.all_world2pix([sky],0)[0]
        return (xy+basis(xy-center)@co).tolist()
    x,y=corrected(r['combined'])
    margin=min(x-32,2079-x,y,4611-y)
    print(name,shift,len(peaks),idx.sum(),checked.sum(),round(test or 0,3),round(x,1),round(y,1),round(margin,1),flush=True)
    return dict(initial_shift=shift.tolist(),center=center.tolist(),correction=co.tolist(),
                nfit=int(idx.sum()),ntest=int(checked.sum()),median_test_arcsec=test,
                margin_px=margin,positions={k:corrected(r[k]) for k in ['combined','through_2018','through_2019']},
                star_xy=peaks[i[idx]].tolist(),star_mag=mag[use][idx].tolist())
if __name__=='__main__':
    out={n:fit(n,r,Path(sys.argv[1])) for n,r in read('forecast.json').items() if 'url' in r}
    (here/'plates.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
