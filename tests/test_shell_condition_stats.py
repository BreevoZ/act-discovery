import numpy as np
from types import SimpleNamespace
from actx import shell_condition_stats as q
from actx.shell_condition_data import train_contribution


def test_alignment():
    rng=np.random.default_rng(123)
    ng,nt,h,n=2,20,4,12
    template=SimpleNamespace(p=np.zeros((ng,4,h)),train=np.arange(nt),
                      grad=rng.normal(size=(nt,ng,4,h)))
    cols=np.array([0,0,1])
    rows=rng.integers(0,4,n)
    mask=np.array([np.ones(n,bool),np.arange(n)%2==0,np.arange(n)%2==1])
    gradient=rng.normal(size=(3,n,2,len(cols),h))
    v=train_contribution(template,cols,rows,gradient,mask)
    np.testing.assert_allclose(v[0],v[1]+v[2],atol=1.e-12)
    ref=sum(np.einsum('th,uph->upt',template.grad[:,c,r],gradient[:,i,:,b])
            for i,r in enumerate(rows) for b,c in enumerate(cols))
    np.testing.assert_allclose(v[0],ref,atol=1.e-12)


def test_pair_deletion():
    rng=np.random.default_rng(3874)
    a=rng.normal(size=(45,1,97,len(q.sc.FIELDS)))
    for field in ['oo','ee','scale']:
        a[...,q.sc.FIELDS.index(field)]**=2
    vals=dict(zip(q.sc.FIELDS,a.transpose(3,0,1,2)))
    vals['residual'][:]=vals['raw']-vals['single']-vals['pair']
    flat=dict(total=a)
    keys,m,x,y,mc,leave,_=q.summarize(flat,np.ones(45,bool),0,'broad')
    assert y.size==0
    np.testing.assert_allclose(m[0],m[1]+m[2],atol=1.e-14)
    np.testing.assert_allclose(x[:,0],x[:,1]+x[:,2],atol=1.e-14)
    assert np.all(mc[0]==0.)
    for r in [0,2,5,25]:
        u=q.summarize(flat,np.arange(45)!=r,0,'broad')[1]
        np.testing.assert_allclose(leave[r],u,atol=1.e-14)
