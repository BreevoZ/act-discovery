import numpy as np
from actx import act_filter_robust_gap as g


def test_outer_program_relaxation_contains_unit_sublevel():
    rng=np.random.default_rng(125141)
    x=rng.normal(size=(42,8,5))
    x[:,:,3]*=1.e-2
    v=x.swapaxes(1,2)@x
    t=v/v[:,:1,:1]
    Q=np.linalg.cholesky(t[:,1:,1:]).swapaxes(1,2)
    base=-np.linalg.solve(t[:,1:,1:],t[:,1:,:1])
    u=Q@base
    env=g.e.Envelope(np.ones((1,4)),.73,rng.uniform(1.e-8,2.e-8,5))
    relax=g.margin(v,env)
    for j in range(5):
        delta=rng.normal(size=u.shape)
        delta*=np.linalg.norm(u,axis=1,keepdims=True)/np.linalg.norm(delta,axis=1,keepdims=True)
        c=np.linalg.solve(Q,u+delta)[:,:,0]
        assert np.all((abs(c)@env.error[1:]+.05*env.error[0])/env.minimum<=relax)


def test_finite_program_bracket():
    x=np.eye(5)[None]
    x[0,1,0]=x[0,0,1]=-.751
    env=g.e.Envelope(np.eye(4),.94,np.full(5,1.e-9))
    hi,low,margin=g.compare(x,env,env)
    expected=1.-2.*.751*.05+.05**2
    assert low[0]<expected<hi['power'][0]
    assert 0.<margin<1.e-6
