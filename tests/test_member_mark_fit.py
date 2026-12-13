from dataclasses import replace
import numpy as np
import pytest
from actx import member_mark_fit as a

f=a.f


def test_design():
    for key,v in a.MODELS.items():
        b=a.design(v)
        assert b.shape==(a.mp.COLS,a.mp.UNIT+a.mp.PER*len(v))
        np.testing.assert_array_less(0.,b.sum(axis=0))
        assert b.sum(axis=1).max()<=1.
    with pytest.raises(ValueError):
        a.design(('L','DIZL'))
    with pytest.raises(KeyError):
        a.design(('no_such_column',))
    rng=np.random.default_rng(275)
    design=a.design((a.FULL,))
    x=rng.normal(size=(12,a.mp.COLS))
    y=x@design
    np.testing.assert_allclose(y[:,a.mp.UNIT:],sum(x[:,a.mp.span(k)] for k in a.FACTORS))


def test_permutations():
    effects=np.arange(1.,5.)
    outcomes={k:np.array([19.+sum(effects[i] for i,t in enumerate(a.FACTORS) if t in k)]) for k in a.SUBSETS}
    ret=a.attributed(outcomes)
    np.testing.assert_allclose([ret[t][0] for t in a.FACTORS],effects)
    outcomes={k:np.array([float('L' in k and 'I' in k)]) for k in a.SUBSETS}
    np.testing.assert_allclose([x[0] for x in a.attributed(outcomes).values()],[0.,.5,0.,.5])


def make():
    rng=np.random.default_rng(13222)
    g,n,d,k,c=13,55,6,4,3
    blocks=14000+np.arange(g)*4
    x=rng.normal(size=(g,n,d))
    part=[rng.normal(size=(g,n,k))+x[:,:,:k]*rho for rho in (.3,-.7,1.2)]
    v=np.concatenate([x,sum(part)],axis=-1)
    t=v@rng.normal(size=(d+k,5))+rng.normal(size=(g,n,5))
    point=rng.normal(size=(g,c,n))
    sky=rng.normal(size=(g,c,2,n))
    z=rng.uniform(.25,1.,size=(g,c))
    z/=z.sum(axis=0)
    h=rng.normal(size=(g,c,2))
    h-=h.mean(axis=0)
    def mean(x):
        return np.einsum('gcjn,gnp->gcjp',sky,x)
    def problem(x):
        return f.Problem(blocks,f.training(blocks,36.),x.swapaxes(1,2)@x,
            x.swapaxes(1,2)@t,np.square(t).sum(axis=1),point@x,mean(x),
            z,h,point@t,mean(t))
    return problem(x),problem(v),{j:(x.swapaxes(1,2)@w,point@w,mean(w)) for j,w in enumerate(part)}


def test_shared_slope():
    base,big,items=make()
    out=a.split_columns(base,big,items)
    result=lambda p:a.vector(f.diagnose(p)[1])
    a.check_sum(out,result(big)-result(base))
    def transformed(w,item):
        cross,r,t=item
        other=replace(base,kernel=r,mean=t,xy=cross)
        b=f.fit(big,w).beta[:,base.kernel.shape[-1]:]
        d=f.fit(other,w).beta
        k=base.maps(w)[1]
        q=other.maps(w)[1]
        return np.stack([(q@b).sum(axis=0),((q-k@d)@b).sum(axis=0)])
    w=np.ones(len(base.block))
    for j,row in items.items():
        v=np.stack([out[j,u] for u in ('direct','partial')],axis=1)
        np.testing.assert_allclose(v[0],transformed(w,row),atol=2.e-9)
        for u in np.random.default_rng(234).normal(size=(3,len(w))):
            eps=1.e-5
            grad=(transformed(w+eps*u,row)-transformed(w-eps*u,row))/(2.*eps)
            np.testing.assert_allclose(grad,np.einsum('g,gkcf->kcf',u,v[1:]),atol=2.e-8)


def test_comparison_family():
    import pandas as pd
    from actx import member_mark_stats as stats
    rows=[]
    for width,off in stats.s.geo.GEO:
        for m in stats.PRIMARY:
            for i,field in enumerate(stats.s.PRIMARY):
                for case in ['main','high']:
                    rows.append(dict(case=case,field=field,outside=0,width=width,offset=off,
                                     contrast=m,two=.005*(i+1)))
    frame=pd.DataFrame(rows)
    t=stats.family(frame)
    assert len(t)==6 and frame.holm.notna().sum()==len(rows)//2
    np.testing.assert_allclose(t.holm,.03)
    with pytest.raises(ValueError):
        stats.family(pd.DataFrame(rows[2:]))
