import numpy as np
from actx import width_moments as m


def simulate(seed):
    rng=np.random.default_rng(seed)
    b=np.repeat(np.arange(12),80)
    projected=rng.integers(3,8,size=len(b))
    k=projected//2
    z=rng.normal(size=len(b))
    f=rng.binomial(k,1./(1.+np.exp(-z)))
    a=5.*k+2.*projected+3.*z+np.sin(b)
    y=np.repeat(a[:,None],len(m.OUTPUTS),axis=1)
    terms={'z':z,'constant':np.ones(len(z)),'redundant':2.*z,'k':k}
    strata=np.column_stack([b,projected,k])
    return strata,f,terms,y


def test_matching_and_density_signal():
    g,f,x,y=simulate(417)
    use=np.ones(len(g),bool)
    assert (f-f.mean())@y[:,0]/np.sum((f-f.mean())**2)>1.
    t=m.gram(g,f,x,y,use)
    v=t.select(m.w.PRIMARY)
    assert t.data['columns']==1 and len(t.order)==1
    p=m.cs.residuals(v.scatter.sum(axis=0))
    mixed=p.T@v.scatter.sum(axis=0)@p
    np.testing.assert_allclose(mixed[0,1],0.,atol=1.e-9)
    y+=np.random.default_rng(97).normal(size=y.shape)
    a=m.gram(g,f,x,y,use)
    h=m.gram(g,f,x,y+.12*f[:,None],use)
    b=m.cs.estimate(a.select(m.w.PRIMARY))
    c=m.cs.estimate(h.select(m.w.PRIMARY))
    np.testing.assert_allclose(c.value[0]-b.value[0],.12,atol=1.e-10)
    np.testing.assert_allclose(c.score[:,0],b.score[:,0],atol=1.e-12)
    np.testing.assert_allclose(c.deleted[:,0]-b.deleted[:,0],.12,atol=1.e-11)
    assert b.value[0]==m.decode({k:np.asarray(v) for k,v in m.extract(a).items()})[0].value[m.OUTPUTS.index(m.w.PRIMARY)]


def test_absorption_direct_and_dropped_single_cell():
    g,f,x,y=simulate(192)
    g[-80:,1]=np.arange(80)
    keep=g[:,0]<11
    diag=np.unique(g[keep],axis=0,return_inverse=True)[1].ravel()
    matrix=np.column_stack([np.eye(diag.max()+1)[diag],x['z'][keep],f[keep]])
    y+=np.random.default_rng(18317).normal(size=y.shape)
    expected=np.linalg.lstsq(matrix,y[keep],rcond=None)[0][-1]
    t=m.gram(g,f,x,y,np.ones(len(g),bool))
    np.testing.assert_array_equal(t.blocks,np.arange(11))
    for j,name in enumerate(m.OUTPUTS):
        e=m.cs.estimate(t.select(name))
        np.testing.assert_allclose(e.value[0],expected[j],atol=1.e-10)
