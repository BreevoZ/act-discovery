"""Validate the Z16e weighted score, split boundary and disjoint regional errors."""
import numpy as np
import pandas as pd
import pytest
from scipy import stats
from actx import pair_depth as a
from actx.quartet import points

d=a.d


def test_rule():
    t=pd.DataFrame(dict(multi=[0.,.499,.5,.6,1.],ratio=[1.,1.,.01,10.,1.],near=[1.,2.,3.,4.,100.]))
    w=d.weights(t)
    np.testing.assert_array_equal(w['deep'],[0.,0.,1.,1.,1.])
    np.testing.assert_array_equal(w['other']+w['deep'],w['all'])
    np.testing.assert_array_equal(w['density'],[1.,1.,16.,1/16,1.])
    np.testing.assert_allclose(w['cap90']*t.near,np.minimum(t.near,np.quantile(t.near,.9)))
    with pytest.raises(ValueError):
        d.weights(t.assign(ratio=0.))


def test_unequal():
    def make(y,block):
        active=np.ones(len(y),bool)
        z=np.mean(y)
        return a.cm.Estimate(block,active,active,['a'],np.array([z]),
                ((y-z)/len(y))[:,None],((y.sum()-y)/(len(y)-1))[:,None])
    x=np.array([1.,2.,0.,5.])
    y=np.array([-.5,.3,.2,3.,-.2,1.,.2])
    e=make(x,15000+np.arange(len(x)))
    f=make(y,14000+np.arange(len(y)))
    v,df=a.unequal(e,f)
    check=stats.ttest_ind(x,y,equal_var=False)
    np.testing.assert_allclose([df[0],(x.mean()-y.mean())/v[0]],[check.df,check.statistic])
    with pytest.raises(ValueError):
        a.unequal(f,f)


def test_weighted_refit():
    rng=np.random.default_rng(30917)
    n=8
    block=np.repeat(15000+np.arange(n),28)
    x=points(rng.uniform(.0,.121,len(block)),rng.uniform(.0,.119,len(block)))
    v=rng.uniform(0.,5300.,len(block))
    y=.0006*v+rng.normal(size=len(v))
    def fit(w):
        o=d.f.prepare(x,v,y,block,0.,step=250.,nb=3,weights=w)
        c=o.cloud(3)
        q=d.f.m.joint_law(o.hist,w)[0]
        z=[]
        for j in range(n):
            keep=(c.region==j)&(o.left%2==o.right%2)
            left,right=[d.u.half_pairs(c,keep&(o.left%2==k)) for k in range(2)]
            t,u=d.u.weighted(left,right,q,o.marks.windows[:1],o.sky.angular[j,None]/2.e4)
            z.append((t[0,0],u[0,0]))
        pred,grad=[np.stack(a) for a in zip(*z)]
        est=d.evaluate(o,0,pred,d.f.total(w,grad))
        ref=d.u.estimate(o,0,pred,grad)
        np.testing.assert_allclose(ref.score*w[:,None],est.score,atol=1.e-12)
        return est
    w=np.geomspace(.0625,16.,n)
    base=fit(w)
    scaled=fit(w*2.5)
    for field in ['value','score','deleted']:
        np.testing.assert_allclose(getattr(base,field),getattr(scaled,field),atol=1.e-11)
    direction=rng.normal(size=n)
    diff=(fit(w*np.exp(.0001*direction)).value-fit(w*np.exp(-.0001*direction)).value)/.0002
    np.testing.assert_allclose(direction@base.score,diff,atol=1.e-9)
