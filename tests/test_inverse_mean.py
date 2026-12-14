import numpy as np
from actx import inverse_mean as m


def trial():
    rng=np.random.default_rng(4552)
    n=61
    cells=rng.integers(0,m.G,n)
    ids=rng.permutation(n)
    rows=np.column_stack([np.zeros((n,2)),cells,ids])
    sign=m.k.c.signs(n)
    return rng,rows,sign


def test_residualized_self_by_individual_selected_source():
    rng,rows,sign=trial()
    b=rng.normal(size=(len(rows),m.R,3))
    h=np.diag([2.,3.,5.])
    unselected,signed=m.signed_gram(rows,sign,b,h)
    raw=m.expand(unselected[None,...,None],0)[0]
    for j in [0,7,15]:
        u=m.expand(signed[None],j)[0]
        for q in [-1.,1.]:
            target=np.zeros_like(u)
            for row,y,t in zip(rows,b,sign[:,j]):
                if t==q:
                    g=int(row[2])
                    sl=slice(g*m.R,(g+1)*m.R)
                    target[sl,sl]+=2.*(np.diag(y[:,0])-y@np.linalg.solve(h,y.T))
            np.testing.assert_allclose(raw+q*u,target,atol=1.e-11)


def test_repeated_center_for_each_selected_half():
    rng,rows,sign=trial()
    sky=rng.normal(size=(len(rows),m.R,2))
    t0=rng.normal(size=(len(rows),2))
    t1=rng.normal(size=(len(rows),2,m.k.D))
    raw,parts=m.centered(rows,sky,t0,t1,sign)
    for i in range(m.k.D):
        for q in [-1.,1.]:
            expected=np.zeros(m.k.P)
            initial=np.zeros_like(expected)
            for row,j,s in zip(rows,sky,sign[:,i]):
                z,source=int(row[2]),int(row[3])
                sl=slice(z*m.R,z*m.R+m.R)
                initial[sl]+=j@t0[source]
                if s==q:
                    expected[sl]+=2.*j@(t0[source]+q*t1[source,:,i])
            np.testing.assert_allclose(initial,raw,atol=1.e-12)
            np.testing.assert_allclose(parts[:,0,i]+q*parts[:,1,i],expected,atol=1.e-12)
