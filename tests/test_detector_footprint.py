import numpy as np
from actx import detector_footprint as f
from test_detector_model import sample


def test_joint_weighting():
    data=sample()
    meta=f.b.info(data,'clean')
    rng=np.random.default_rng(643)
    w=rng.uniform(.2,1.7,size=(4,len(data['block'])))
    new=f.fit(f.totals(data,meta),w)
    for weight,est in zip(w,new):
        z=dict(data)
        z['q']=weight[:,None]*data['q']
        z['h']=weight[:,None,None,None]*data['h']
        z['table']=weight[data['cell'],None,None,None]*data['table']
        truth=f.b.summary(z,meta)[0].sum(axis=0)[:,0]@f.MAP.T
        np.testing.assert_allclose(truth,est,atol=1.e-12)
    sub=data['block']
    groups=np.arange(len(sub)+2)
    weights=rng.uniform(.1,2.,size=(4,len(groups)))
    weights[:,sub]=w
    y,u,repeats,_,idx=f.compare({**data,'n':np.ones((len(sub),3,3),int)},'clean',groups,weights)
    np.testing.assert_array_equal(idx,sub)
    np.testing.assert_allclose(repeats,new,atol=1.e-12)
    np.testing.assert_array_equal(u[-2:],0.)
