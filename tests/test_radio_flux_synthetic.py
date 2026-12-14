import numpy as np
from actx import radio_flux_synthetic as gen


def test_simulation_block_estimator():
    rng=np.random.default_rng(74)
    r=gen.fields(rng,2,blocks=8,per_half=6,change=.1,inner=True)
    for label in ['regional','patch','pooled']:
        res=gen.contributions(r,label)
        for k in range(9):
            a=r if k==0 else np.delete(r,k-1,axis=1)
            v=a[0]
            ids=np.arange(v[...,0,0].size)
            sky=np.repeat(np.arange(v.shape[0]),12)
            strata=np.tile(np.repeat([0,1],6),v.shape[0])
            if label=='pooled':
                sky*=0
            if label!='patch':
                strata*=0
            _,j=gen.f.g.index(sky,strata)
            values=v.reshape(-1,2,4)
            groups=gen.f.g.combine(j,values)
            by=gen.f.g.cross(groups).sum(axis=0)-gen.f.g.cross(values).sum(axis=0)
            np.testing.assert_allclose(res[0,k],np.r_[by[0],by[1:4]-by[4:]])
