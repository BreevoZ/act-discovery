import numpy as np
import pytest
from actx import velocity_square_stats as s
from actx import velocity_square_sky as m


def test_pooled_and_local_models():
    rng=np.random.default_rng(1674)
    g=[]
    t=[]
    for j in range(25):
        q=rng.normal(size=180)
        a=rng.normal(size=len(q))*.002
        d=rng.random(len(q))+.3
        columns=m.factors(q,d,a)
        z=np.column_stack([np.ones(len(q)),q,np.sign(q)])
        sky=columns[:,1:3]@np.array([[3.,-4.,.125],[1.,0.,.4]])+z@rng.normal(size=(3,3))
        w,gram,rank=m.residual(z,columns,np.exp(.1*q))
        assert rank==3
        np.testing.assert_allclose(z.T@w,0.,atol=1.e-10)
        g.append(gram)
        t.append(w.T@sky)
    g,t=np.array(g),np.array(t)
    v={x[0]:x[1] for x in s.estimate(g,t)}
    for key in ['joint','area']:
        np.testing.assert_allclose(v[key+'_D'],[3.,-4.,.125],atol=1.e-10)
        np.testing.assert_allclose(v[key+'_X'],[1.,0.,.4],atol=1.e-10)
    np.testing.assert_allclose(v['total'],v['part_D']+v['part_X']+v['part_P'])


def test_joint_residual_and_jackknife():
    rng=np.random.default_rng(7243)
    b=15
    w=rng.normal(size=(b,34,2))
    t=rng.normal(size=(b,34,4))
    g=w.transpose(0,2,1)@w
    u=w.transpose(0,2,1)@t
    beta,inv,loo=s.joint(g,u)
    idx=np.arange(b)
    for j in range(b):
        ix=idx!=j
        ref=np.linalg.lstsq(w[ix].reshape(-1,2),t[ix].reshape(-1,4),rcond=None)[0]
        np.testing.assert_allclose(loo[j],ref,atol=1.e-10)
        step=1.e-5
        gg=g.sum(axis=0)+step*g[j]
        uu=u.sum(axis=0)+step*u[j]
        np.testing.assert_allclose((np.linalg.solve(gg,uu)-beta)/step,inv[j],atol=1.e-7)
    with pytest.raises(ArithmeticError):
        s.joint(np.ones_like(g),u)
