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
