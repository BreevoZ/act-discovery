"""Z3b, Z1. Evaluate exact mask cuts on a common set of RA displacements."""
import ctypes as ct
from functools import lru_cache
from time import monotonic
import numpy as np
import pandas as pd
from astropy.io import fits
from .velocity_data import raw,grid,sample,atomic,PIVOT,OUT,FOLDER,RADIUS,WIDE
from .geometry import ARCMIN,car_xy
from .cap_mask import prefix
from .sky_basis import F64,compile_local

FAR=75.
RA=np.array([0]+[u*s for u in (18,24,36,48,60,90,120,180,240,360,480,720,960,1200,1500,1800)
                  for s in (-1,1)])
NEAR=int((abs(RA)<=60).sum())


@lru_cache(maxsize=1)
def native():
    f=compile_local('sky_shifts').shifts
    i,x=ct.c_int,ct.c_double
    def buf(kind):
        return np.ctypeslib.ndpointer(dtype=kind,flags='C_CONTIGUOUS')
    f.argtypes=[i]*5+[buf(np.uint16),F64,buf(np.int32)]+[x]*3+[buf(np.uint8),i]
    f.restype=i
    return f


def flags(table,h,ra,dec,small,wide,near=NEAR,shifts=RA,workers=6):
    x,y=car_xy(h,ra,dec)
    ny,nx=h['NAXIS2'],h['NAXIS1']
    step=np.deg2rad(h['CDELT2'])
    geo=np.ascontiguousarray(np.c_[x,y,np.deg2rad(dec)],float)
    delta=np.asarray(shifts)*ARCMIN/step
    offset=np.ascontiguousarray(np.rint(delta),np.int32)
    if (table.shape!=(ny,nx+1) or not 1<=workers<=10 or not 0.<small<=wide<=100. or
        offset.ndim!=1 or not 1<=near<=len(offset) or not np.allclose(delta,offset,atol=1.e-9,rtol=0.) or
        abs(offset).max()>nx//2 or np.max(abs(geo[:,2]))>1.25 or not np.isfinite(geo).all() or
        not np.isclose(step,-np.deg2rad(h['CDELT1'])) or wide*ARCMIN/step>.02*nx):
        raise ValueError('Invalid shift inputs')
    out=np.zeros((len(x),len(offset)),np.uint8)
    rc=native()(len(x),len(offset),near,ny,nx,table,geo,offset,small*ARCMIN,wide*ARCMIN,step,out,workers)
    if rc:
        raise ValueError('Mask test failed')
    return out


def source():
    """Both source masks have the same half-pixel offset as the footprint."""
    with (fits.open(raw('sources4'),memmap=True,do_not_scale_image_data=True) as f,
          fits.open(raw('inpaint4'),memmap=True,do_not_scale_image_data=True) as g):
        h=f[0].header.copy()
        for key in ['CRPIX1','CRPIX2','CRVAL1','CRVAL2','CDELT1','CDELT2','NAXIS1','NAXIS2','BZERO','BSCALE']:
            assert h[key]==g[0].header[key]
        assert h['BZERO']==-128 and h['BSCALE']==1
        u=(f[0].data==128)
        u&=g[0].data==128
        a=prefix(u,.99)
    return h,a


def filename(tag):
    return FOLDER/f'mask_offsets_{tag}.npz'


def load(tag,d):
    with np.load(filename(tag)) as v:
        np.testing.assert_equal(v['ids'],d.id.values)
        np.testing.assert_equal(v['offset'],RA)
        return v['footprint'],v['clear']


def main():
    start=monotonic()
    answers={}
    for name in ['footprint','clear']:
        h,a=grid('mask4') if name=='footprint' else source()
        params=(WIDE,FAR,NEAR) if name=='footprint' else (RADIUS,WIDE,len(RA))
        for tag in PIVOT:
            d=sample(tag)
            order=np.argsort(d.dec.values,kind='stable')
            t=flags(a,h,d.ra.values[order],d.dec.values[order],*params)
            v=np.empty_like(t)
            v[order]=t
            assert (v[:,0]>=1).all()
            if name=='clear':
                np.testing.assert_equal(v[:,0]==2,d.strict)
            answers.setdefault(tag,{})[name]=v
            print(name,tag,len(d),round(monotonic()-start,1),flush=True)
        del a
    rows=[]
    for tag in PIVOT:
        d=sample(tag)
        f,s=answers[tag].values()
        atomic(filename(tag),ids=d.id.values,offset=RA,**answers[tag])
        for i,r in enumerate(RA):
            rows.append(dict(survey=tag,offset=r,n=len(d),valid=((f[:,i]>0)&(s[:,i]>0)).sum(),
                        strict=((f[:,i]>0)&(s[:,i]==2)).sum(),
                        gradient=((f[:,i]==2)&(s[:,i]==2)&(abs(d.dec.values)<18.5)).sum()
                          if i<NEAR else np.nan))
    x=pd.DataFrame(rows)
    print(x[x.offset==0].to_string(index=False))
    x.to_csv(OUT/'sky_shifts.csv',index=False)


if __name__=='__main__':
    main()

