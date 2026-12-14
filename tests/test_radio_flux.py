import numpy as np
from actx import radio_flux_data as d


def test_signed_sums_against_all_ordered_pairs():
    rng=np.random.default_rng(79035)
    for n in [52,126,321]:
        field=rng.integers(0,n//3,n)
        sky=field%7
        strata=rng.integers(0,3,n)
        faint=rng.random(n)<.25
        weight=np.where(rng.random(n)<.6,1.,-.125)
        values=rng.normal(size=(n,3))
        b,x,gross,same,_=d.products(sky,strata,field,faint,weight,values)
        check=np.zeros_like(x)
        raw,dup=0.,0.
        for i in np.flatnonzero(faint):
            for j in np.flatnonzero(~faint):
                if sky[i]!=sky[j] or strata[i]!=strata[j]:
                    continue
                w=weight[i]*weight[j]
                raw+=w
                if field[i]==field[j]:
                    dup+=w
                else:
                    k=np.searchsorted(b,sky[i])
                    check[k]+=w*np.r_[1.,values[i],values[j]]
        np.testing.assert_allclose(x,check,atol=1.e-12)
        assert raw==gross and dup==same


def test_symmetry():
    n=240
    rng=np.random.default_rng(27)
    x=rng.normal(size=(n,2))
    faint=np.arange(n)%2==0
    def calc(y):
        return d.summarize(d.products(np.arange(n)//20,np.zeros(n),np.arange(n),y,
                                 np.ones(n),x)[1])
    np.testing.assert_allclose(calc(faint)[:,2],-calc(~faint)[:,2],atol=1.e-12)
