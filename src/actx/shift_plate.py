"""Z1 controls. Real apertures on displaced sightlines including their undisplaced references."""
from time import monotonic
import numpy as np
import pandas as pd
from .sky_shifts import load,RA,PIVOT,sample,FOLDER,atomic,OUT
from .ilc_cov import strips
from .velocity_aperture import integrate,read
from .blackbody import read as read_b

R=[1.5,2.1]
FIELDS=['B','Y','T','C']


def path(tag):
    return FOLDER/f'offsky_{tag}.npz'


def apertures(tag,d):
    with np.load(path(tag)) as f:
        for k,v in [('ids',d.id.values),('offset',RA),('radii',R),('names',FIELDS)]:
            np.testing.assert_equal(f[k],v)
        return f['data']


def measure(tag,h,sky,u,workers=4):
    start=monotonic()
    d=sample(tag)
    a,c=load(tag,d)
    valid=(a>0)&(c>0)
    n=len(d)
    cells=np.full((n,len(RA),len(R),len(FIELDS)),np.nan,dtype='f4')
    order=np.argsort(d.dec.values,kind='stable')
    for i in range(0,n,5000):
        select=order[i:i+5000]
        col,row=np.nonzero(valid[select].T)
        ids=select[row]
        obs,_=integrate(h,sky[:4],(d.ra.values[ids]+RA[col]/60.)%360.,d.dec.values[ids],
                        radii=R,workers=workers)
        cells[ids,col]=obs*u[:4]
        if not i%100000:
            print(tag,i,n,round(monotonic()-start,1),flush=True)
    if not np.isfinite(cells[valid]).all():
        raise ValueError('Missing valid sky data')
    v=read(tag,d)[:,:2]
    b=read_b(tag,d)[:,:2]
    target=np.stack([b,v[:,:,2],v[:,:,0],v[:,:,1]],axis=-1)
    np.testing.assert_allclose(cells[:,0],target,rtol=7.e-8,atol=5.e-9)
    atomic(path(tag),ids=d.id.values,offset=RA,radii=R,names=FIELDS,data=cells)
    for j,t in enumerate(FIELDS):
        diff=cells[:,0,:,j]-target[:,:,j]
        yield dict(survey=tag,field=t,offsets=len(RA),sightlines=valid.sum(),n=n,
                   max_error=abs(diff).max(),rms_error=np.sqrt(np.mean(diff*diff)))


if __name__=='__main__':
    with strips() as (h,sky,u,_):
        a=pd.DataFrame([row for tag in PIVOT for row in measure(tag,h,sky,u)])
    print(a.to_string(index=False))
    a.to_csv(OUT/'shift_plate.csv',index=False,float_format='%.12g')

