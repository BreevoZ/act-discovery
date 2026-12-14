import numpy as np
import pytest
from actx import radio_gradient as g


def test_strip_contrasts_cancel_log_flux_terms_everywhere():
    n=420
    r=np.random.default_rng(105)
    ra=r.uniform(0.,360.,n)
    group=g.s.region(ra)
    side=r.random(n)<.5
    u=group+r.normal(size=n)
    v=u+.1*side
    values=np.column_stack([v,u,u-v])
    z=g.Sample(np.arange(n),side,ra,ra,group,side.astype(float)[:,None],values,
               ['alpha','peak','size'])
    mean,support=g.describe(z)
    assert support['both']==20
    for scale in g.a.GRID:
        f=g.estimate(z,scale)
        np.testing.assert_allclose(mean[1]-mean[0],f.value,atol=1.e-10)
        np.testing.assert_allclose(f.delete[:,2],-.1,atol=1.e-10)
    z.y[0,0]+=.1
    with pytest.raises(AssertionError):
        g.estimate(z,(6,0))


def test_complement_uses_both_survey_origins():
    a=np.array([-39.,-35.6,-34.2,-34.,-31.,-35.,-29.])
    v={'original':np.array([1,0,1,0,0,0,0],bool)}
    for k in ['n','s']:
        v[k+'_dec']=a
        v[k+'_lat']=np.array([32.,-29.,28.,-25.,16.,24.,32.])
        v[k+'_ra']=np.zeros_like(a)
    def chosen(key):
        return np.flatnonzero(g.geography(v,key)[0])
    np.testing.assert_equal(chosen('outside'),[1,3])
    np.testing.assert_equal(chosen('inside'),[0,2])
    np.testing.assert_equal(chosen('lower'),[4])
    np.testing.assert_equal(chosen('all'),np.arange(5))

def test_no_common_strata_marks_unsupported_not_zero(monkeypatch):
    z=g.Sample(np.arange(2),np.array([True,False]),np.array([36.,162.]),np.zeros(2),
               np.arange(2),np.ones((2,1)),np.ones((2,1)),['alpha'])
    monkeypatch.setattr(g,'design',lambda *args:z)
    out={'support':[]}
    g.assess(None,'outside','high_lat',out)
    assert out['support'][0]['both']==0 and 'value' not in out['support'][0]
    with pytest.raises(ValueError):
        g.assess(None,'outside','main',out)
