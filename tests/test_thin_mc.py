import numpy as np
from actx import thin_mc as m


def test_recompute_center_before_multiplying_signs():
    d=m.d
    rng=np.random.default_rng(2612)
    g=9
    u=rng.normal(size=(g,d.NREP,d.NCH,d.B+1,6))
    v=rng.normal(size=(g,d.NREP,d.NCH,3))
    r=rng.normal(size=(g,d.D,3,2))
    center=rng.normal(size=2)
    z=dict(proj=u,sky=v,t=r)
    for j in range(d.D):
        q,i=divmod(j,d.B)
        a,b,c,x=m.direction(z,center,j)
        for s in (-1.,1.):
            t=center+(np.array([s,s,1.])@r[:,j]).sum(axis=0)
            op=np.zeros(d.NCH)
            op[0]=1.
            op[1:3]=-t
            op[3+3*i:6+3*i]=[s,s,1.]
            comb=np.array([1.,s,s,1.])
            np.testing.assert_allclose(comb@x,op@v[:,q],atol=2.e-13)
            for val,k in [(b,1+i),(c,1+(i+1)%d.B)]:
                target=op@(u[:,q,:,0]+s*u[:,q,:,k])
                np.testing.assert_allclose(comb@(a+s*val),target,atol=2.e-13)


def test_grouped_targets():
    rng=np.random.default_rng(218)
    n=7
    d=m.d
    g=rng.normal(size=(n,70,m.P))
    gram=g.transpose(0,2,1)@g
    b=rng.normal(size=(n,m.P,m.F))
    p=d.f.Problem(np.arange(n),np.ones((n,n))-np.eye(n),gram,b,
               np.full((n,m.F),2.),rng.normal(size=(n,1,m.P)),rng.normal(size=(n,1,2,m.P)),
               np.ones((n,1))/n,np.zeros((n,1,2)),rng.normal(size=(n,1,m.F)),
               rng.normal(size=(n,1,2,m.F)))
    real=m.t.Joint(p,np.broadcast_to(np.eye(m.P),gram.shape),rng.normal(size=(n,1,2,m.P)),
                  rng.normal(size=(n,1,1,2,m.P)),np.arange(n)[:,None])
    full=m.combine(real,m.t.injection(real,m.inj.templates()))
    for key in m.MODELS:
        joint=m.slim(full,m.pick(key))
        star,base,known=m.targets(joint)
        direct=joint.evaluate(np.ones(n),.5)
        for name in ['observed','shared','independent','anchor','neighbor','gain']:
            np.testing.assert_allclose(np.squeeze(direct[name]),known[name],atol=2.e-12)
        np.testing.assert_allclose(.5*(known['shared']+known['disjoint']),known['independent'])
