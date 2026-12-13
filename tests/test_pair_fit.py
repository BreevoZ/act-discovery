import numpy as np
import pytest
from actx import pair_fit as f
from actx.quartet import points


def inputs():
    rng=np.random.default_rng(4563)
    b=np.repeat(np.arange(8),17)
    x=points(.14*rng.random(len(b))+b*9.,.14*rng.random(len(b)))
    v=rng.uniform(100.,7150.,len(b))
    y=rng.normal(size=len(b))+.0002*v
    return x,v,y,b


def test_fitted_gradient():
    x,v,y,b=inputs()
    def build(w,fixed=None):
        return f.prepare(x,v,y,b,0.,step=250.,weights=w,fixed=fixed,nb=4)
    folds=np.arange(8)%2
    def run(a):
        return f.fit(a,folds,0,{'d':a.sky},k=2)['d']
    w=np.ones(8)
    d=build(w)
    r=run(d)
    q=f.m.joint_law(d.hist,w)[0]
    for i in [0,1,5,6]:
        s=np.eye(8)[i]
        pos=run(build(w+.0001*s)).value
        neg=run(build(w-.0001*s)).value
        direct=run(build(w-s,q)).value
        np.testing.assert_allclose(r.deleted[i],direct,atol=1.e-11)
        np.testing.assert_allclose((pos-neg)/.0002,r.score[i],atol=1.e-9,rtol=2.e-7)


def test_fold_swap_offset_and_units():
    x,v,y,b=inputs()
    def run(y0,fold,k=1):
        d=f.prepare(x,v,y0,b,0.,nb=4)
        return f.fit(d,fold,k,{'d':d.sky},k=4)['d']
    fold=np.arange(8)%2
    a=run(y,fold)
    c=run(y,1-fold)
    u=run(y*2.-.477,fold)
    np.testing.assert_allclose(a.value,c.value,atol=1.e-12)
    np.testing.assert_allclose(a.score,c.score,atol=1.e-12)
    for name in a.names:
        if 'sign' in name or 'pressure' in name:
            j=a.names.index(name)
            s=1. if 'sign' in name else 2.
            np.testing.assert_allclose(u.value[j],s*a.value[j],atol=2.e-12)
            np.testing.assert_allclose(u.score[:,j],s*a.score[:,j],atol=2.e-12)
    with pytest.raises(ValueError):
        run(y,np.ones(len(fold),int))
