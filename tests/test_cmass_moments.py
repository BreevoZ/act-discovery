"""Finite differences and exact refits including shared survey cells."""
import numpy as np
from actx import cmass_moments as m


def test_geographic_derivatives_and_refits():
    rng=np.random.default_rng(422)
    ids=np.arange(6)+16001
    target=np.arange(7)+16003
    source=rng.normal(size=(6,40,4))
    source[:,:,-1]+=.3*source[:,:,1]
    scatter=source.transpose(0,2,1)@source
    a=rng.normal(size=(7,20,4))
    outside=a.transpose(0,2,1)@a
    counts=np.full(len(a),20.)
    u=rng.normal(size=(7,3,5))
    u[:,:,0]=np.exp(u[:,:,0])
    fit=m.Fit(ids,np.full(6,40),scatter,*m.linearize(scatter))
    g=m.validate(fit,target,counts,outside)
    q=m.apply(fit,target,u)
    assert (g.trained&g.tested).sum()==4
    def direct(index,step):
        s=1.+step*(ids==index)
        t=1.+step*(target==index)
        beta=m.solve(np.einsum('i,ikl->kl',s,scatter))
        moments=np.einsum('i,ikl->kl',t,outside).reshape(1,-1)
        v=m.grid_function(beta[None],np.column_stack([[t@counts],moments]))
        w=m.galaxy_function(beta[None],np.einsum('i,ijk->jk',t,u).reshape(1,-1))
        return [np.array(list(x.values())).ravel() for x in (v,w)]
    eps=1.e-5
    for i,b in enumerate(g.block):
        left=direct(b,eps)
        right=direct(b,-eps)
        delete=direct(b,-1.)
        for j,z in enumerate((g,q)):
            np.testing.assert_allclose((left[j]-right[j])/(2.*eps),z.score[i],atol=1.e-9,rtol=1.e-7)
            np.testing.assert_allclose(delete[j],z.deleted[i],atol=1.e-12)
    for name in m.SCHEMES:
        t=q.subset([name+'_'+k for k in ('observed','forecast','remaining')])
        np.testing.assert_allclose(t.value[0],t.value[1:].sum())
        np.testing.assert_allclose(t.score[:,0],t.score[:,1:].sum(axis=1),atol=1.e-13)
    np.testing.assert_allclose(q.score[~q.tested,q.names.index('exact_observed')],0.,atol=1.e-12)


def test_disjoint_exact_transfer():
    rng=np.random.default_rng(77)
    s=rng.normal(size=(17,200,3))
    s-=s.mean(axis=1,keepdims=True)
    beta=np.array([.9,-.3,.1])
    z=np.concatenate([s,(s@beta)[:,:,None]],axis=2)
    a=z.transpose(0,2,1)@z
    fit=m.Fit(np.arange(8),np.full(8,200),a[:8],*m.linearize(a[:8]))
    check=m.validate(fit,np.arange(8,17),np.full(9,200.),a[8:])
    np.testing.assert_allclose(fit.beta,beta)
    v=check.subset(['corr','slope','relative'])
    np.testing.assert_allclose(v.value,1.)
    np.testing.assert_allclose(v.score,0.,atol=1.e-12)
    np.testing.assert_allclose(v.deleted,1.,atol=1.e-12)


def test_centering_and_exclusion():
    names=m.cg.fields('external')
    x=np.arange(len(names),dtype=float)
    a=[x@m.matrix('external','mv_low','outer',view) for view in ('center','control','paired')]
    np.testing.assert_equal(a[0],a[1]+a[2])
    assert a[0].shape==(4,)
    assert a[2][0]==1.
