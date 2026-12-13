import numpy as np
import pytest
from types import SimpleNamespace
from actx import disjoint_north as v
from test_disjoint_data import sky


def test_independent_optical_aggregation():
    a,c=sky(7478)
    t=SimpleNamespace(x=a.xyz,v=a.velocity,block=a.block,n=a.density,edge=a.central)
    for band in ['near','far']:
        z=v.d.accumulate(a,c,band)
        b,out,meta=v.count(t,band)
        np.testing.assert_array_equal(b,z['block'])
        assert meta['members']==z['members']
        for i,key in enumerate(v.variants(band)):
            j=v.d.variants(band).index(key)
            np.testing.assert_allclose(out[:,i],z['total'][:,j,:,0])
            area=np.unique(a.block,return_counts=True)
            if np.sum(out[:,i].sum(axis=1)>0)<6:
                with pytest.raises(ValueError,match='too few'):
                    v.parameters(b,out[:,i],area)
                continue
            estimates=v.parameters(b,out[:,i],area)
            if min(np.sum(out[:,i]>0,axis=0))<2:
                with pytest.raises(ValueError,match='sign support'):
                    v.s.signed(b,z['total'][:,j])
                continue
            ref=v.s.signed(b,z['total'][:,j])
            np.testing.assert_allclose(estimates['S'].value,ref.value[:1])
            np.testing.assert_allclose(estimates['S'].score,ref.score[:,:1])
