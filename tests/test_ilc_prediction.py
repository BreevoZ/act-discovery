import numpy as np
import pytest
from actx import ilc_prediction as t


def ilc(c,response):
    z=np.linalg.solve(c,response)
    return np.linalg.solve(response.T@z,z.T)


@pytest.mark.parametrize('k',[1,2,6,9])
def test_prediction_without_channel_responses_matches_joint_solution(k):
    rng=np.random.default_rng(77191+k)
    for repeat in range(8):
        n=3*k+4
        d=rng.normal(size=(n,n))
        c=d.T@d+np.eye(n)
        a=rng.normal(size=(n,k))
        b=rng.normal(size=(n,k))
        wa,wb=ilc(c,a),ilc(c,b)
        w=ilc(c,np.column_stack([a,b]))[:k]
        raw=np.vstack([wa,wb])
        predicted=t.constrained(raw@c@raw.T,k)@raw
        np.testing.assert_allclose(predicted,w,atol=1.e-12)
        np.testing.assert_allclose(predicted@b,0.,atol=1.e-12)
        np.testing.assert_allclose(predicted@a,np.eye(k),atol=1.e-12)
        if k>1:
            assert np.linalg.norm(t.constrained(raw@c@raw.T,k,True)@raw-w)>1.e-6
        cov=np.vstack([wa,w,wb])@c@np.vstack([wa,w,wb]).T
        z=t.regressions(cov,k)
        np.testing.assert_allclose(z[2],z[3],atol=1.e-12)
        if k==1:
            np.testing.assert_allclose(z[1],z[2],atol=1.e-12)
        assert t.diagnostics(cov,k)['ty_max']<1.e-10
        assert t.diagnostics(cov,k)['tb_max']<1.e-10


def test_scatter_centering_and_invariance_to_unavailable_target():
    rng=np.random.default_rng(7176)
    x=rng.normal(size=(4,910,19))+rng.normal(size=19)
    x[:,:,0]=1.
    def model(x):
        c=t.covariance(x.transpose(0,2,1)@x)
        np.testing.assert_allclose(c,np.array([np.cov(v[:,1:],rowvar=False,bias=True) for v in x]))
        return t.regressions(c,6)
    original=model(x)
    x[:,:,7:13]+=x[:,:,1:7]*1.e4
    update=model(x)
    np.testing.assert_allclose(original[:,:3],update[:,:3],atol=1.e-12)
    assert np.linalg.norm(original[:,3]-update[:,3])>1.e4
    with pytest.raises(np.linalg.LinAlgError):
        t.constrained(np.ones((2,2)),1)
