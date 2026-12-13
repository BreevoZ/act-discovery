import numpy as np
from actx import even_bound_noise as m


def test_noise_products():
    rng=np.random.default_rng(76)
    def gram(k):
        x=rng.normal(size=(6,9,k))
        return x.transpose(0,2,1)@x
    z=dict(site=gram(2),shared=gram(2),walk=gram(2),noise=gram(4),
           sign=np.zeros((6,2)),linear=np.ones((6,2)),even=.03*rng.normal(size=(6,2)),
           attack=np.tile(np.array([[.6,-.1],[.03,.04]]),(6,1,1)))
    cov=m.covariance(z,.25,2.)
    for i,v in enumerate(cov):
        ref=np.kron(.75*z['site'][i]+.25*z['shared'][i],z['noise'][i])+np.kron(4*z['walk'][i],np.ones((4,4)))
        np.testing.assert_allclose(v,ref)
    a=list(m.simulate(z,m.SETTINGS[4],128))
    assert len(a)==8
    assert np.isclose(a[0]['bound'],a[0]['shift']) and np.isclose(a[4]['shift'],.003)
    assert all(q['protected']<=q['raw'] and q['any_miss']>=q['lower_miss'] for q in a)
