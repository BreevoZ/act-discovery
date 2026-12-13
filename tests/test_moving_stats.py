import numpy as np
import pandas as pd
import pytest
from actx import moving_stats as m
from actx import moving_radius as s


def test_axes_and_scaling():
    rng=np.random.default_rng(428)
    samples=[s.empty(k,(300,295,260)) for k in range(20)]
    for v in samples:
        v['n'][:]=int(rng.integers(135,201))
        v['response'][:]=rng.normal(size=v['response'].shape)
        v['total'][:]=rng.normal(size=v['total'].shape)
    data=s.stack(samples)
    n,block,z,f=m.model_data(data,2)
    np.testing.assert_array_equal(block,np.arange(20))
    np.testing.assert_equal(z[0,0,1,0,2],samples[0]['response'][2,0,2,0,1])
    np.testing.assert_equal(z[0,2,-2,0,1],samples[0]['response'][2,0,1,2,1]-
                            samples[0]['response'][2,0,1,2,3])
    assert f.shape==z.shape[:3]+(3,)
    raw=np.einsum('gcfij,c->gfij',z,m.al.FILTERS['edge'])
    beta,u,loo=m.al.matrices(raw,n)
    vals=m.measure(beta[1],u[:,1],loo[:,1],'trace')
    matrix=data['response'][:,2,:,:,:,1].sum(axis=0)/n.sum()
    h=matrix[:,:,3]-.5*(matrix[:,:,2]+matrix[:,:,4])
    direct=np.diag(h).mean()-h[~np.eye(3,dtype=bool)].mean()
    np.testing.assert_allclose(vals['value'],direct)
    x=(raw[:,1]*m.al.TRACE).sum(axis=(1,2))
    score=(x-direct*n)/n.sum()
    np.testing.assert_allclose(vals['se'],score.std(ddof=1)*np.sqrt(len(n)))


def test_holm():
    rows=[]
    for model in s.r.MODELS:
        for f in ('edge','broad'):
            for survey in s.r.cx.TAGS:
                for w,y in m.a.GEO:
                    for fld in m.Y+m.NULL+['matched']:
                        for kind in ['trace','all']:
                            rows.append(dict(model=model,filter=f,survey=survey,width=w,offset=y,
                                         field=fld,test=kind,one=.01,two=.021))
    data=pd.DataFrame(rows)
    m.adjust(data)
    for key,p in [('maps',.08),('catalog',.04),('controls',.126)]:
        np.testing.assert_allclose(data[data.family.eq(key)].adjusted.values,p)
    with pytest.raises(ValueError):
        m.adjust(pd.DataFrame(rows[1:]))
