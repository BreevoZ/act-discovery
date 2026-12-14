import numpy as np
import pytest
from actx import radio_scatter as s


def sample():
    r=s.r
    gen=np.random.default_rng(546)
    cells=np.r_[13000:13059,14000:14060]
    n=len(cells)
    a=gen.uniform(.3,3.,size=(n,2,2,len(r.m.SCATTER)))
    a[:,:,:,0]=100.
    x=np.zeros((n,len(r.m.FLUX)-1,len(r.m.COUNT)))
    u=np.zeros((n,len(r.m.FLUX)-1,len(r.POST)))
    sub=gen.integers(10,100,(n,len(r.m.FLUX)-1))
    x[:,:,0]=sub
    u[:,:,0]=sub
    samp=r.Sample(0,cells,a,x,u)
    log=np.log(r.amplitude(a,'T'))/r.SCALE
    mid=log-log.mean()
    i=r.m.COUNT.index('S0')
    x[:,:,i]=sub*.4
    x[:,r.bins(r.BRIGHT),i]=sub[:,r.bins(r.BRIGHT)]*(.5+.02*mid[:,None])
    j=r.POST.index('pair_T_1')
    u[:,:,j]=sub*(gen.normal(size=sub.shape[1])+.37*mid[:,None])
    return samp


def test_flux_edges_and_weighted_pass_differences():
    v=sample()
    np.testing.assert_array_equal(s.m.FLUX[:-1][s.r.bins(s.r.BRIGHT)],
                    [50,60,70,80,90,100,125,150,175])
    with pytest.raises(ValueError):
        s.r.bins((15.,22.))
    z=s.mask(v,'main')
    ref=v.values(True,s.r.REF)[:,0]
    n=v.values(True,s.r.BRIGHT)[:,0]
    np.testing.assert_allclose(z.w,1./(1./ref+1./n))
    f=s.regression(z,(6,0))
    np.testing.assert_allclose(f.loo[:,z.names.index('gap_S0')],.02,atol=1.e-12)


def test_intercept_in_each_flux_bin_and_fixed_half_coverage():
    v=sample()
    v.sky[2,1,1,0]=49
    assert not v.support()[2]
    assert v.support(25)[2]
    z=s.response(v,'flux',s.r.BRIGHT)
    assert not (z.cell==v.cells[2]).any()
    f=s.regression(z,(18,0))
    np.testing.assert_allclose(f.loo[:,z.names.index('pair_T_1')],.37,atol=1.e-11)
