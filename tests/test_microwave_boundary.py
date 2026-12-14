import numpy as np
import pandas as pd
from actx import microwave_boundary as a


def test_region_deletion_means():
    rng=np.random.default_rng(372)
    blocks=rng.integers(0,30,size=200)
    y=rng.normal(size=(200,3))
    k=rng.integers(0,4,size=200)
    c,n,v=a.windows(y,np.eye(4)[k],blocks)
    for i,cell in enumerate(np.r_[-1,c]):
        for j in range(4):
            np.testing.assert_allclose(v[i,j],y[(blocks!=cell)&(k==j)].mean(axis=0))
    k[blocks==0]=4
    assert a.windows(y,np.eye(5)[k],blocks) is None


def test_signed_jump_across_ra_seam_and_other_boundaries():
    for cut,(axis,at,radius,sgn) in a.CUTS.items():
        rows=[]
        for d in np.arange(-.95,.96,.1)*radius:
            for sign in [1,-1]:
                for hit in [0,1]:
                    x=dict(ra=(at+d)%360. if axis=='x' else 224.,dec=at+d if axis=='y' else -12.,
                           hit=hit,tag='test',sx=sign,sy=sign)
                    for k in a.MAPS:
                        x[axis+'_'+k]=7.*sign+(4.-hit)*np.sign(sgn*d)
                    rows.extend([x]*(1+int(sign*d>0)))
        for group,goal in zip(a.GROUP,[8.,6.,2.]):
            z=a.window(pd.DataFrame(rows),cut,group,cluster=3.)
            np.testing.assert_allclose(z[3],goal)
            np.testing.assert_allclose(z[5],goal)
