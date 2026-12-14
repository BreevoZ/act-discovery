import numpy as np
from actx import act_filter_stack as s


def test_grouped_sites_and_deletions():
    m=np.array([2,4,3,2])
    idx=np.repeat(np.arange(4),m)
    sky=s.k.w.loc(np.arange(len(idx))*30.,np.arange(len(idx))*-2.)
    z=s.Frame(sky[:4],sky,idx,m[idx],idx,None)
    y=np.arange(2*len(idx)).reshape(-1,2)
    use=np.array([True,False,True,True])
    _,t=z.inputs(y,'main',use)
    _,b=z.inputs(y,'anchor',use)
    np.testing.assert_allclose(b,np.stack([y[idx==j].mean(axis=0)/3. for j in [0,2,3]]))
    np.testing.assert_allclose(b.sum(axis=0),t.sum(axis=0))
    _,v=z.inputs(y,'root')
    e=np.stack([np.mean(y[idx==j]**2,axis=0) for j in range(4)]).mean(axis=0)
    u=(v**2).sum(axis=0)
    np.testing.assert_allclose(u[1]/u[0],e[1]/e[0])


def test_harmonic_and_diagonal_inputs():
    sky=s.k.w.loc(np.arange(7)*40.,np.arange(7)*-4.)
    y=np.arange(14).reshape(-1,2)*.03
    mat=s.k.gram(sky,y,threads=1)
    row,blocks=s.summarize(mat,{})
    direct=y.T@y
    assert abs(blocks[0]['cross']-direct[0,1])<1.e-11
    assert row['bound']==max(r['bound'] for r in blocks)
    for b in blocks[1:]:
        k=np.arange(b['low'],b['high']+1)
        c=np.average(mat[k],axis=0,weights=2*k+1)
        np.testing.assert_allclose(c[:2],[b['A'],b['V']])
