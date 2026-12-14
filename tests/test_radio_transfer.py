import numpy as np
import pytest
from actx import radio_transfer as f


@pytest.mark.parametrize('slope',[False,True])
def test_transfer_refits_at_every_deletion(slope):
    rng=np.random.default_rng(4464)
    n=500
    edges=np.array([2.,4.,9.])
    b=rng.integers(0,13,n)
    r=rng.uniform(.01,9.,n)
    x=rng.uniform(3.,25.,n)
    train,d,a=rng.random((3,n))>.46
    y=rng.normal(size=n)+3.*x+r
    z=rng.normal(size=n)
    results,_=f.fit(b,r,x,y,z,train,~train,d,a,edges,slope)
    j=np.searchsorted(edges,r)
    for k in range(14):
        use=b!=k-1
        expected=np.zeros(n)
        for g in range(3):
            t=use&train&(j==g)
            s=use&~train&(j==g)
            if slope:
                w=np.column_stack([np.ones(n),x])
                expected[s]=w[s]@np.linalg.lstsq(w[t],y[t],rcond=None)[0]
            else:
                expected[s]=y[t].mean()
        sub=use&~train
        diff=expected[d&sub].mean()-expected[a&sub].mean()
        rms=np.sqrt(np.mean((expected[sub]-y[sub])**2))
        np.testing.assert_allclose(results['pred'][k],diff,atol=1.e-11)
        np.testing.assert_allclose(results['rmse'][k],rms,atol=1.e-10)


def test_distinct_and_alternating_pairs_by_direct_enumeration():
    rng=np.random.default_rng(33409)
    v0=rng.random((21,4))>.6
    y0=rng.normal(size=21)
    v=rng.random((21,16,4))>.45
    y=rng.normal(size=(21,16))
    keep=rng.random(y.shape)>.3
    keep[:2,1::2]=False
    sums,ok=f.comparison(v0,y0,v,y,keep)
    np.testing.assert_equal(ok[:2],False)
    for i in range(21):
        idx=np.flatnonzero(keep[i])
        for j in range(4):
            val=np.mean([v[i,k,j]*y[i,h] for k in idx for h in idx if k!=h])
            np.testing.assert_allclose(sums[i,4,j,1],val,atol=1.e-14)
            if ok[i]:
                alt=np.mean([v[i,k,j]*y[i,idx[idx%2!=k%2]].mean() for k in idx])
                np.testing.assert_allclose(sums[i,5,j,1],alt,atol=1.e-14)
