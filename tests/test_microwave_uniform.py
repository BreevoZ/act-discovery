import numpy as np
from actx import microwave_uniform as u


def test_direct_counterfactual_signs():
    x=np.array([0,400,43197,1723])
    y=np.array([33,1476,7560,10220])
    p=u.a.box(x,y)
    rng=np.random.default_rng(6234)
    data=[rng.normal(size=len(p['j'])) for _ in range(3)]
    expected=[]
    for dx in [-1.,1.]:
        for dy in [-1.,1.]:
            z=u.a.measure(p,np.full(len(x),dx),np.full(len(x),dy),data)
            expected.append(u.signed(z,dx,dy))
    result=u.control(p,data,len(x))
    np.testing.assert_allclose(result,np.mean(expected,axis=0),atol=1.e-13)
    np.testing.assert_allclose(result[:,:,10,:,1:],0.,atol=1.e-13)
