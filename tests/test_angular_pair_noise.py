import numpy as np
from actx import angular_pair_noise as q


def test_joint_endpoint_noise():
    rng=np.random.default_rng(578)
    n=29
    i,j=np.triu_indices(n,1)
    temp=rng.uniform(4.5,8.,len(i))
    gap=rng.uniform(100.,500.,len(i))
    graph=q.d.g.subset((i,j,temp,gap),n,4.5,8.,250.)
    y=rng.normal(size=n)
    w=q.d.g.optimize(graph,y,np.column_stack([y*y,np.sign(y)]),stops=[1,2])
    group=np.arange(n)//4
    lookup=np.eye(group.max()+1)[group]
    V=.75*np.eye(n)+.25*lookup@lookup.T
    R=np.stack([a.r for a in w])
    B=np.eye(n)[graph.i]-np.eye(n)[graph.j]
    F=np.stack([a.f for a in w])
    u={k:v[None] for k,v in q.matrices(graph,w,group).items()}
    C=np.array([[1.,.3],[.3,1.7]])
    u['map_cov']=C[None]
    actual,vertex,edge=q.covariance(u,.25)
    np.testing.assert_allclose(actual[0],np.kron(R@V@R.T,C),atol=1.e-12)
    np.testing.assert_allclose(vertex[0],np.kron(R@R.T,C),atol=1.e-12)
    delta=B@V@B.T
    np.testing.assert_allclose(edge[0],np.kron(F@np.diag(np.diag(delta))@F.T,C),atol=1.e-12)
    g=q.root(actual)
    np.testing.assert_allclose(g[0]@g[0].T,actual[0],atol=1.e-12)
