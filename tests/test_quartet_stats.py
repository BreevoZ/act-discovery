import numpy as np
from actx import quartet_simulation as s,quartet_stats as g


def test_directional_controls():
    v=s.generate(n=40000,batch=10000)
    assert np.isfinite(v.mcse).all()
    def measured(model,key):
        return v[(v.model==model)&(v.quantity==key)&(v.band=='cut')].iloc[0]
    for name in ['A','win','H','P6']:
        k=measured('isotropic',name)
        assert abs(k.value)<5.*k.mcse
    assert measured('two_pairs','A').value>.8
    assert abs(measured('permuted_pairs','A').value)<.02
    assert measured('triple','H').value<-.12
    assert measured('cut_by_angular_pair','A').value>.05


def test_families_ties_signs_and_absent_tests():
    v=[]
    for m in ['A','H']:
        for k in g.TARGET:
            v.append(dict(family=g.family('main','full',m,k),t=1.,df=10,p=.01))
    v.append(dict(family='pairing',t=-7.,df=10,p=1.e-5))
    ans=g.adjust(v)
    np.testing.assert_allclose(ans.adjusted,[.03,.03,.06,.06,.06,.06,1.])
    assert g.family('main','mean','none','P6')=='diagnostic'
    assert g.family('main','strata','A',g.f.Y)=='diagnostic'
    a=g.signs(np.ones((10,2)),draws=20000)
    assert a[0]==a[1] and .001<a[0]<.0035
