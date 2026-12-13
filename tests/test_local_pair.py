import numpy as np
import pytest
from actx import local_pair as u
from actx.quartet import points


def test_coordinates():
    x=points(np.array([-2.,-1.,0.,1.,2.])%360,np.array([-2.,-1.,0.,1.,2.]))
    w=np.ones(5)
    for axis in ['ra','dec']:
        d,e=u.median_distance(x,x,w,axis)
        np.testing.assert_allclose(d,e)
        np.testing.assert_allclose(d,np.arange(-2,3)*60.,atol=.08)
    w[0]=6.
    d,_=u.median_distance(x,x,w,'dec')
    np.testing.assert_allclose(d,np.arange(5)*60.,atol=1.e-12)
    with pytest.raises(ValueError):
        u.median_distance(x,x,-w,'dec')


def test_bins():
    d=np.array([-5.,1.,6.,-4.,-8.,8.,9.])
    i,j=np.triu_indices(len(d),k=1)
    w=np.arange(len(d))+1.
    r=u.bins(i,j,np.zeros(len(i),int),w,d,4.,1)
    np.testing.assert_allclose(r[:,0],[5.,3.*6+3.*7+6.*7])
    a=np.array([[2.,5.,8.],[2.,3.,5.]])
    p=u.pooled(a)
    np.testing.assert_allclose(p.sum(axis=1),a.sum(axis=1))
    np.testing.assert_allclose(p.sum(axis=0),a.sum(axis=0))
    with pytest.raises(ValueError):
        u.normalization(np.zeros((2,3,3)),np.zeros((2,2,3)))


def test_full_local():
    rng=np.random.default_rng(357246)
    block=np.repeat(np.arange(7),30)
    x=points(rng.uniform(1.,1.129,len(block)),rng.uniform(-.045,.07,len(block)))
    v=rng.uniform(0.,5000.,len(block))
    y=rng.normal(size=len(v))+.0004*v
    def compute(w,fixed=None):
        o=u.f.prepare(x,v,y,block,0.,step=250.,nb=3,weights=w,fixed=fixed)
        p=o.cloud(3)
        q=u.m.joint_law(o.hist,w)[0] if fixed is None else fixed
        t=[]
        for j in range(len(w)):
            half=o.left%2
            keep=(p.region==j)&(half==o.right%2)
            a,b=[u.half_pairs(p,keep&(half==s)) for s in range(2)]
            info=o.sky.angular[j]
            norm=info[None]/4.e5
            z,grad=u.weighted(a,b,q,o.marks.windows[:1],norm)
            # Independent comparison with directly centered endpoint products.
            mat=u.g.grid_matrix(o.marks.windows[0],p.nvel)
            def edges(h):
                v=np.eye(p.nvel)
                i,k=h.first,h.second
                c,d=v[i]-q[0],v[k]-q[0]
                e=h.y[:,None]*v[i]-q[1]
                f=h.z[:,None]*v[k]-q[1]
                return [(g,h) for g,h in [(c,d),(e,d),(c,f)]]
            left=edges(a)
            right=edges(b)
            scale=norm[0,a.angle[:,None],b.angle]
            def pair(l,r):
                return np.sum(scale*.5*((l[0]@mat@r[0].T)*(l[1]@mat@r[1].T)
                                   +(l[0]@mat@r[1].T)*(l[1]@mat@r[0].T)))
            U=pair(left[0],right[0])
            V=sum(pair(l,right[0])+pair(left[0],r) for l,r in zip(left[1:],right[1:]))/4.
            np.testing.assert_allclose(z[0,0],[U,V],atol=1.e-13)
            t.append((z[0,0],grad[0,0]))
        yhat=u.estimate(o,0,*[np.stack(s) for s in zip(*t)])
        return yhat,q
    w=np.ones(7)
    a,q=compute(w)
    j=3
    e=np.eye(7)[j]
    b=compute(w-e,q)[0]
    np.testing.assert_allclose(b.value,a.deleted[j],atol=1.e-11)
    delta=(compute(w+.0001*e)[0].value-compute(w-.0001*e)[0].value)/.0002
    np.testing.assert_allclose(delta,a.score[j],atol=1.e-9)


def test_omitted_area_and_aggregate():
    from actx import local_pair_data as l
    rng=np.random.default_rng(65)
    b=np.repeat(15000+np.arange(9),40)
    x=points(rng.uniform(0.,.128,len(b)),rng.uniform(0.,.1,len(b)))
    a=u.f.prepare(x,rng.uniform(0.,4000.,len(b)),rng.normal(size=len(b)),b,0.)
    ok=np.arange(9)!=3
    q=u.f.m.joint_law(a.hist,a.weights)[0]
    t=l.restrict(a,(x,b),ok)
    assert not np.any(t.region==3)
    sel=b!=15003
    o=u.f.prepare(x[sel],a.marks.val[sel,0],a.marks.val[sel,1],b[sel],0.,fixed=q)
    np.testing.assert_allclose(t.total[ok],o.total,atol=1.e-11)
    np.testing.assert_allclose(t.grad,o.grad,atol=1.e-10)
    np.testing.assert_array_equal(t.sky.pairs[ok],o.sky.pairs)
    P=rng.normal(size=(9,2))
    D=rng.normal(size=(9,3,t.hist.shape[-1]))
    y=u.estimate(t,0,P,D)
    z=u.estimate(t,0,P,D.sum(axis=0))
    np.testing.assert_allclose(z.score,y.score,atol=1.e-14)
