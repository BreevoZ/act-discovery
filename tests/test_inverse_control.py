import numpy as np
from actx import inverse_control as r


def test_inverse_remainder_components():
    rng=np.random.default_rng(1987)
    n,d,s=9,5,3
    x=rng.normal(size=(n,19,d))
    gram=x.transpose(0,2,1)@x
    a=rng.normal(size=(n,19,d))
    dg=.013*(a.transpose(0,2,1)@a-gram)
    rhs=rng.normal(size=(n,d,s))
    db=rng.normal(size=rhs.shape)*.1
    proj=rng.normal(size=(n,d))
    dk=rng.normal(size=proj.shape)*.1
    beta=np.linalg.solve(gram,rhs)
    adj=np.linalg.solve(gram,proj[:,:,None])[:,:,0]
    terms=[]
    for q in [-1.,1.]:
        new=np.linalg.solve(gram+q*dg,rhs+q*db)
        parts=r.pieces(proj,beta,adj,q*dk,q*dg,q*db,new-beta)
        terms.append(parts)
    def mean(key):
        return .5*(terms[0][key]+terms[1][key])
    np.testing.assert_allclose(mean('linear'),0.,atol=1.e-12)
    np.testing.assert_allclose(mean('nonlinear'),mean('raw'),atol=1.e-12)
    assert np.max(abs(mean('raw')))>1.e-5
