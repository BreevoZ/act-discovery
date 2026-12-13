"""Checks of matched designs and unequal-weight joint sign inference."""
import itertools
import numpy as np
import pandas as pd
from actx import depth_contrast as dc


def fake():
    d=[]
    for b in [0,1,2]:
        for tag in ['random','elg']:
            for tile in [1,2,3]:
                for z in [0,1]:
                    for scheme in ['unit','published','exact']:
                        n = (40 if tile!=1 else 160)+b+20*z
                        if b==1 and tile==3 and tag=='elg' and z==0:
                            n=4
                        if b==2 and tile==1 and tag=='random':
                            n=2
                        w=n*(2 if scheme=='published' else 1)
                        y = b+z+tile*(1 if tag=='elg' else .3)
                        if scheme=='exact':
                            y = z+2*tile
                        if scheme=='published':
                            y += 4*tile
                        d.append(dict(block=b,cap='north',upper=z,tile=tile,tag=tag,
                                      scheme=scheme,exposure=w,n=n,f=w*y))
    return pd.DataFrame(d)


def test_matched():
    p=dc.matched(fake(),'elg',['f'])
    assert set(p.block)=={0}
    np.testing.assert_allclose(p.weight, [32,45])
    b,m,arms=dc.reduce_pairs(p,['f'])
    assert m[0]==77
    assert len(b)==1
    # Random positions pool both artificial redshifts with arm-specific counts.
    diff=-2.+.6+60./100.-180./340.
    for k,v in dict(M=-4,U=diff,W=diff,local=diff-4.,correction=0).items():
        np.testing.assert_allclose(arms['AB'][k],v,atol=1.e-12)
    expected=1+45./77-(.3+180./340.)
    np.testing.assert_allclose(arms['A']['U'],expected)


def test_sensitivity():
    p=dc.matched(fake(),'elg',['f'],deep=2,min_block=1)
    assert len(p)==4
    assert p.Bn.sum()==(40+60)*2+(41+61+4+61)
    q=dc.matched(fake(),'elg',['f'],half=1,min_block=1)
    assert len(q)==2
    np.testing.assert_array_equal(q.upper,1)


def test_studentization():
    z=np.array([[1.,-2.],[3.,0.],[7.,1.],[0.,6.]])
    q=np.array([[1,2],[2,0],[6,3],[0,4]],float)
    q/=q.sum(axis=0)
    signs=np.array(list(itertools.product([-1.,1.],repeat=4)))
    got=dc.randomized_t(signs,z,q)
    for i,s in enumerate(signs):
        for j in range(2):
            ok=q[:,j]>0
            x=z[ok,j]*s[ok]
            y,h,_=dc.regions.location(x[:,None],q[ok,j])
            np.testing.assert_allclose(got[i,j],y[0]/np.sqrt((h*h).sum()*1.5),rtol=1e-12)
