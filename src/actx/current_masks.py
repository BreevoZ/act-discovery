"""P4. Exact native disk membership on DR6.02 binary source masks."""
from time import monotonic
import numpy as np
from astropy.io import fits
from .angular_analysis import data
from .angular_window import common_sample,SHIFTS
from .bridge_measure import atomic
from .cap_mask import prefix,caps
from .fetch import DERIVED,raw

FILE=DERIVED/'current_masks.npz'
RADII=[1,3,8,17]
KEYS=['inpaint4','sources4']


def compare(key):
    """Audit sign conventions and re-used holes without loading two floating maps."""
    with fits.open(raw(key),memmap=False) as curr,fits.open(raw(key[:-1]),memmap=True) as prev:
        hdr=curr[0].header.copy()
        image=curr[0].data
        assert image.dtype==np.int8 and image.min()==0 and image.max()==1
        assert 0<image.mean()<.1
        assert all(hdr[x]==prev[0].header[x] for x in ['CTYPE1','CTYPE2','CRVAL1','CRVAL2','CRPIX1',
                                                       'CRPIX2','CDELT1','CDELT2','NAXIS1','NAXIS2'])
        old=prev[0].data
        agree=0
        for i in range(0,len(old),128):
            a=old[i:i+128]
            agree+=np.count_nonzero((1-image[i:i+128])==a)
        print(key,'mismatches to inverted older release',image.size-agree,flush=True)
        # Current 1 designates a hole. cap_mask takes 1 for usable locations.
        return hdr,prefix(image==0,.99),image.size-agree


def build(a,common):
    n,m=len(a),common.sum()
    ra=a.ra.values
    dec=a.dec.values
    where=np.r_[ra,((ra[common][None,:]+SHIFTS[:,None])%360.).ravel()]
    lat=np.r_[dec,np.tile(dec[common],len(SHIFTS))]
    assert len(where)==n+len(SHIFTS)*m
    order=np.argsort(lat,kind='stable')
    values={}
    start=monotonic()
    for key in KEYS:
        hdr,grid,diff=compare(key)
        values[key+'_diff']=diff
        values[key+'_holes']=grid[:,-1].sum()
        print(key,'excluded pixels',values[key+'_holes'],flush=True)
        last=np.ones(len(where),dtype=bool)
        for r in RADII:
            flag=np.empty(len(where),bool)
            flag[order]=caps(grid,hdr,where[order],lat[order],r)
            assert not (flag&~last).any()
            last=flag
            values[key+'_'+str(r)]=flag
            print(key,r,flag[:n].sum(),flag[n:].mean(),round(monotonic()-start,1),flush=True)
        del grid
    atomic(FILE,ids=a.id.values,shifts=SHIFTS,common=common,**values)


def read(a,common):
    with np.load(FILE) as z:
        np.testing.assert_equal(a.id.values,z['ids'])
        np.testing.assert_equal(z['shifts'],SHIFTS)
        np.testing.assert_equal(z['common'],common)
        raw={k:[z[k+'_'+str(r)] for r in RADII] for k in KEYS}
        raw['joint']=[u&v for u,v in zip(*raw.values())]
        passed={(key,r):x[:len(a)] for key,v in raw.items() for r,x in zip(RADII,v)}
        displaced={r:x[len(a):].reshape(len(SHIFTS),-1) for r,x in zip(RADII,raw['joint'])}
        return passed,displaced


if __name__=='__main__':
    a=data(['cib4'])[0]
    build(a,common_sample(a))
