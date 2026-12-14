import numpy as np
from actx import act_filter_alias_power as z


def test_power_aggregate_and_deletion():
    rng=np.random.default_rng(11991)
    n=321
    keep=rng.uniform(size=(n,8))>.5
    keep[:,:2]=True
    v=z.f.Data(rng.uniform(0.,360.,n),keep,keep.copy(),rng.normal(size=(n,8,8)),
               rng.normal(size=(n,8,3)),np.ones(n,bool),np.ones(n,bool))
    ntest=v.test.sum()
    x=z.design(*rng.random((2,ntest)))
    y=z.vectors(v)
    tab=z.sufficient(v,x,y)
    sub=np.arange(n)%7==0
    q=z.f.rowsum(tab,v.fold(),5)-z.f.rowsum(tab[sub],v.fold()[sub],5)
    t=z.f.Data(*(a[~sub] for a in vars(v).values()))
    mask=~sub[np.nonzero(v.test)[0]]
    test=z.f.estimate(t)
    for center in [False,True]:
        beta,power,coeff=z.solve(q[None],center)
        b,avg,*_=z.explicit(t,x[mask],y[mask],coeff[0],center)
        np.testing.assert_allclose(beta[0],b,atol=1.e-11)
        np.testing.assert_allclose(power[0],avg,atol=1.e-11)
        if not center:
            np.testing.assert_allclose(avg,test[3][[z.f.J,1]],atol=1.e-11)


def test_known_harmonic():
    rx=np.random.default_rng(11992).random((2,450))
    s=z.design(*rx)
    v=1.+.35*np.cos(4.*np.pi*rx[0])
    beta=np.linalg.lstsq(s,v,rcond=None)[0]
    np.testing.assert_allclose(beta[[0,z.J]],[1.,.35])
