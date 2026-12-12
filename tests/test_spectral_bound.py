import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2
from actx.spectral_bound import prepare,bound,frontier,lift,vertex_bound,frames
from actx.index_test import minimum


def fixture(seed=9,p=2):
    g=np.random.default_rng(seed)
    A=g.normal(size=(p+1,2,2))
    A[0]+=np.eye(2)*2.
    A[1:]*=.35
    s=g.normal(size=(110,)+A.shape)*.015
    s-=s.mean(axis=0)
    return A,s


def objective(A,s,x):
    u=np.r_[np.cos(x[0]),np.sin(x[0])]
    t=np.r_[1.,x[1:]]
    v=np.einsum('a,aij,j->i',t,A,u)
    w=np.einsum('a,gaij,j->gi',t,s,u)
    return v@np.linalg.solve(w.T@w*(len(s)/(len(s)-1)),v)


def test_vertices_and_exact_zero_radius():
    A,s=fixture()
    M,W=prepare(A,s)
    v=np.array([[1.,0.,0.,0.],[0.,1.,0.,0.]])
    q,l=vertex_bound(M,W,v,frames([.2,.6]))
    gen=np.random.default_rng(94)
    for i in range(2):
        for _ in range(100):
            u=gen.uniform(-1.,1.,4)*[1.,1.,.2,.6]
            u[i]=1.
            x=np.r_[np.arctan2(u[1],u[0]),u[2:]]
            assert objective(A,s,x)>l[i]-1.e-8
    a=s[:,0].reshape(len(s),4)
    ref=minimum(A[0],a.T@a*(len(s)/(len(s)-1)))
    z=bound(M,W,[0.,0.])
    assert z['lower']<=ref['q']<=z['upper']+1.e-8
    x=np.array([1.,2.,3.,4.])
    np.testing.assert_array_equal(lift(x),[1.,2.,3.,6.,4.,8.])


def test_full_search_and_frontier():
    g=np.random.default_rng(741)
    for seed in range(4):
        A,s=fixture(seed=seed)
        M,W=prepare(A,s)
        for radii in [[.5,0.],[.75,.5]]:
            r=bound(M,W,radii)
            assert r['gap']<1.e-4
            lim=[(None,None)]+[(-z,z) for z in radii]
            val=min(minimize(lambda x:objective(A,s,x),x,bounds=lim).fun
                    for x in g.normal(size=(12,3)))
            assert r['lower']<=val+1.e-7 and val<=r['upper']+1.e-6
            v=np.r_[np.deg2rad(r['angle']+90.),r['lambda1'],r['lambda2']]
            np.testing.assert_allclose(objective(A,s,v),r['upper'],atol=1.e-8)


def test_single_interval_crossing_known():
    # Alternate exactly cancels first response at lambda 1. Constant projection variance.
    A=np.array([[[1.,0.],[0.,2.]],[[-1.,0.],[0.,0.]]])
    s=np.zeros((8,2,2,2))
    s[:4,0]=np.eye(4).reshape(4,2,2)
    s[4:]=-s[:4]
    s*=np.sqrt(7./16.)*.1
    q=chi2.isf(.05,2)
    x=1.-.1*np.sqrt(q)
    t=prepare(A,s)
    a,b,k=frontier(*t)
    assert k=='bracket' and a<=x<=b and b-a<.0021
    assert bound(*t,[1.2])['upper']<1.e-4

