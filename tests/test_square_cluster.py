import numpy as np
from actx import square_cluster as s


def test_many_candidates():
    p=lambda x:s.cp.c.points(np.asarray(x,float),np.zeros(len(x)))
    cat=s.cp.Catalogs(p([359.99,.1,90.]),np.array([.2,.55,1.]),np.ones(3),p([.1,60.]))
    pos=p([0.,20.,90.,89.9])
    z=np.array([.56,.1,1.041,.96])
    d,xray,link=s.nearby(pos,z,cat)
    np.testing.assert_allclose(d,[.6,1194.,0.,6.],atol=1.e-9)
    np.testing.assert_array_equal(link,[1,0,0,0])
    assert max(s.verify(pos,z,cat,d,xray,link))<1.e-8


def test_restricted_products():
    rng=np.random.default_rng(30653)
    n=150
    z=np.column_stack([np.ones(n),rng.normal(size=(n,3))])
    x=rng.normal(size=(n,2))
    y=rng.normal(size=(n,len(s.FIELDS)))
    y+=x@rng.normal(size=(2,y.shape[1]))+z@rng.normal(size=(z.shape[1],y.shape[1]))
    px,py,k=s.residuals(z,x,y)
    assert k==z.shape[1]
    for j in range(2):
        a=np.column_stack([z,x[:,1-j]])
        ref=np.column_stack([x[:,j],y])
        residual=ref-a@np.linalg.pinv(a)@ref
        np.testing.assert_allclose(px[:,j],residual[:,0],atol=1.e-10)
        np.testing.assert_allclose(py[:,j],residual[:,1:],atol=1.e-10)
    ang=rng.integers(0,4,size=n)
    inside=ang<3
    link=inside&(rng.random(n)>.6)
    sign=rng.integers(-1,2,size=n)
    tags=np.column_stack([np.eye(4,dtype=bool)[ang],link,inside&~link,inside,
                         sign>0,sign<0,sign==0,x[:,0]>1.,x[:,1]>1.])
    tab=s.partition(px,py,y,tags)
    assert tab.shape==(len(s.SETS),2,4,4)
    j=s.SETS.index('bright1.0')
    for l in range(y.shape[1]):
        for q in range(2):
            use=y[:,l]>1.
            ref=[px[use,q]@py[use,q,l],px[use,q]@y[use,l],px[use,q]@px[use,q],sum(use)]
            np.testing.assert_allclose(tab[j,q,l],ref,atol=1.e-10)
    alt=y+z@rng.normal(size=(k,y.shape[1]))
    v,r,_=s.residuals(z,x,alt)
    np.testing.assert_allclose(s.partition(v,r,alt,tags)[:12,:,:,0],tab[:12,:,:,0],atol=1.e-9)


def test_no_partial_degrees():
    v=np.ones((3,2))
    u,w,k=s.residuals(np.eye(3),v,np.ones((3,4)))
    np.testing.assert_allclose(u,0.)
    np.testing.assert_allclose(w,0.)
    assert k==3
