import numpy as np
import pandas as pd
from actx import member_mark_projection as p


def test_column_order():
    rng=np.random.default_rng(713)
    h=dict(CRPIX1=21601.,CRPIX2=2400.5,CRVAL1=0.,CRVAL2=0.,NAXIS1=43200,NAXIS2=4800,
           CDELT1=-1./120.,CDELT2=1./120.,CTYPE1='RA---CAR',CTYPE2='DEC--CAR')
    shape=(32,71)
    y0,x0=2297,21559
    n=800
    x=rng.uniform(-55,124,n)
    y=rng.uniform(-71,72,n)
    s=rng.normal(size=(n,len(p.LABELS)))*.1
    s[:,:4]=rng.uniform(-.185,.75,(n,4))
    tab=pd.DataFrame(dict(ra=(180.-(x+x0)/120.)%360.,dec=(y+y0-2399.5)/120.,
                z=rng.uniform(.4001,1.0999,n),weight=1.+s[:,:4].sum(axis=1)))
    patch=p.sh.cell.Patch(None,None,(y0-2399.5)*p.sh.cell.STEP,np.ones(shape),None,(y0,x0))
    cat=p.Catalog(h,tab,s)
    layers=cat.layers(patch)
    v=np.concatenate([p.band(layers,0,12),p.band(layers,12,20)])
    yy,xx=np.mgrid[:shape[0]:3,:shape[1]:2].reshape(2,-1)
    np.testing.assert_allclose(v[yy,xx,p.UNIT:],cat.brute(patch,xx,yy),atol=1.e-10)
    base=p.sh.Sources(h,tab).select(patch).band(0,32)
    a,b=p.mapping()
    np.testing.assert_allclose(v@a,base@b,atol=1.e-9)
    q=np.c_[np.ones((len(xx),3)),v[yy,xx],np.ones((len(xx),5))]
    t=np.c_[np.ones((len(xx),3)),base[yy,xx],np.ones((len(xx),5))]
    np.testing.assert_allclose(q@p.include_fields(a),t@p.include_fields(b),atol=1.e-10)


def test_upper_triangle():
    rng=np.random.default_rng(2097)
    x=rng.normal(size=(3,2,45,p.DIM))
    a=x.swapaxes(-2,-1)@x
    z=dict(triangle=a[:,:,p.I,p.J])
    for j in (0,1):
        np.testing.assert_allclose(p.expand(z,j),a[:,j],atol=1.e-12)
