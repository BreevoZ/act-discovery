import numpy as np
import pandas as pd
from actx import racs_ablation as m


def sample():
    n=6
    a=np.linspace(20.,120.,n)
    w=pd.DataFrame(dict(F=a,D=np.linspace(-.2,.3,n),dec=np.full(n,-35.),
          flux=a*.95,p_flux=a/.95,s_flux=a*1.05,n_flux=a*.76,code=np.arange(n)%2))
    w['H']=np.log(w.s_flux/w.F)
    w['A']=np.log(w.n_flux/w.F)/m.b.NORTH
    w['B']=np.log(w.n_flux/w.s_flux)/m.b.LEGACY
    for k in ['wide','p_wide','noise','p_noise','sep','radius','p_radius','p_beam1',
              'p_beam2','s_sep','s_compact','n_sep','n_compact']:
        w[k]=1.
    return w


def test_consistent_epoch_replacement():
    w=sample()
    x=m.radio_epoch(w,'both',True)
    np.testing.assert_allclose(x['f'],np.log(w.flux/80.))
    np.testing.assert_allclose(x['H']*.2,np.log(w.s_flux/w.flux))
    np.testing.assert_allclose((x['A']-.7)*m.b.NORTH,np.log(w.n_flux/w.flux))
    np.testing.assert_allclose(x['B'],m.radio_epoch(w,'both',False)['B'])


def test_early_metadata_drop():
    w=sample()
    d=m.design(w,'both')
    assert d['n_full'].shape[1]==d['s_full'].shape[1]==d['full'].shape[1]-10
    assert d['none_signed'].shape[1]==d['signed'].shape[1]-15
    w['code']=1-w.code
    w['p_beam1']=w.p_beam1*2.
    w['p_flux']=w.p_flux*.8
    q=m.design(w,'both')
    np.testing.assert_equal(d['first_only'],q['first_only'])
    assert not np.array_equal(d['early'],q['early'])
    assert not np.array_equal(d['late'],q['late'])


def test_log_gain_differences():
    t=m.design(sample(),'both')
    rng=np.random.default_rng(880)
    y=np.array([0.,0.,1.,0.,1.,1.])
    p,d=m.gain(t,rng.normal(size=(len(t),len(y))),y,'both')
    direct=p['s_signed'][:,6]-p['s_full'][:,6]-p['signed'][:,6]+p['full'][:,6]
    np.testing.assert_allclose(d['attenuate_s'][:,0],direct,atol=1.e-13)
    np.testing.assert_allclose(d['total_late'][:,1],p['late'][:,7]-p['full'][:,7],atol=1.e-13)
