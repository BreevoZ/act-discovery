import numpy as np
import pandas as pd
from scipy.stats import t
from actx.edge_inference import evaluation,ratio_info,resample
from actx.measure import sky_blocks


def data():
    g=np.random.default_rng(9128)
    a=pd.DataFrame(dict(ra=np.repeat(np.arange(5.,355.,12.),np.arange(2,32)),dec=1.))
    y=g.normal(size=len(a))
    u=g.normal(size=(len(a),2))
    u[:,0]+=.4+.2*y
    return a,y,u,g.random(len(a))<.8


def test_joint_mark_score():
    a,y,u,k=data()
    v=ratio_info(a,y,u,k)
    o=evaluation(v)
    d=(u[:,0]-u[:,1])[k]
    m=y[k]
    c=(d-d.mean())*(m-m.mean())
    groups=sky_blocks(a.ra.values[k],a.dec.values[k])
    totals=pd.Series(c-c.mean()).groupby(groups).sum().values
    n=len(totals)
    np.testing.assert_allclose(o['centered'],c.mean())
    np.testing.assert_allclose(o['se']**2,n/(n-1)*(totals@totals)/len(c)**2)
    np.testing.assert_allclose(o['change'],c.mean()/d.mean())
    np.testing.assert_allclose(o['marginal'],(m@d)/d.sum())
    q=(d*m-o['marginal_lo']*d)
    diff=pd.Series(q-q.mean()).groupby(groups).sum().values
    np.testing.assert_allclose(q.sum()/np.linalg.norm(diff),t.ppf(.975,n-1)*np.sqrt(n/(n-1)))
    l=resample(v,draws=99)
    c=np.array([evaluation(ratio_info(a.iloc[k],m,u[k],groups!=j))['change'] for j in np.unique(groups)])
    np.testing.assert_allclose([l['delete_min'],l['delete_max']],[c.min(),c.max()])


def test_mark_offset_and_weak_denominator():
    a,y,u,k=data()
    o=evaluation(ratio_info(a,y,u,k))
    r=evaluation(ratio_info(a,y-4.,u,k))
    for key in ('centered','change','se','t','p','change_lo','change_hi'):
        np.testing.assert_allclose(o[key],r[key],atol=1.e-12)
    for key in ('marginal','marginal_lo','marginal_hi'):
        np.testing.assert_allclose(o[key],4.+r[key],atol=1.e-12)
    u[:,0]-=o['denominator']
    r=evaluation(ratio_info(a,y,u,k))
    assert r['marginal_set'] in ['all','outside']
    assert r['change_set'] in ['all','outside']


def test_toy_limits_and_failure_modes():
    from actx.edge_mock import integrate
    d=integrate('one_count',h=.0001)
    np.testing.assert_allclose([d['ratio'],d['excess'],d['count']],[.7,0.,9.9],atol=1.e-8)
    d=integrate('clean',h=.0001)
    np.testing.assert_allclose([d['ratio'],d['excess']],[d['entrant'],.07],atol=1.e-8)
    assert integrate('demote')['ratio']<0.
    assert abs(integrate('cancel')['den'])<1.e-12
    assert integrate('radius')['den']<0.
    assert integrate('abrupt')['ratio']>1.5
    assert abs(integrate('blur',.025)['den'])<.03
    assert integrate('rounding')['den']>.195


def test_toy_batch_matches_geo():
    from actx.edge_mock import score_moments
    a,y,u,k=data()
    v=ratio_info(a,y,u,k)
    o=evaluation(v)
    d,m=(u[:,0]-u[:,1])[k],y[k]
    groups=sky_blocks(a.ra.values[k],a.dec.values[k])
    totals=pd.DataFrame(dict(count=1.,A=d,M=m,L=d*m,extra=0.)).groupby(groups).sum().values
    avg,s=score_moments(totals[None])
    for j,key in enumerate(['D','M','L']):
        np.testing.assert_allclose(avg[key][0],v['avg'][j])
        if key!='M':
            np.testing.assert_allclose(s[key][0],v['score'][:,j],atol=1.e-14)
    np.testing.assert_allclose(avg['H'][0],o['centered'])
    np.testing.assert_allclose(np.sqrt((s['H'][0]**2).sum()*len(totals)/(len(totals)-1)),o['se'])
