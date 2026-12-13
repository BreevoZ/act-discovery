import numpy as np
from actx import member_partition as part

f=part.f


def test_projected_rings():
    rng=np.random.default_rng(24886)
    n,c,p=11,4,44
    blocks=14000+np.arange(n)*5
    x=rng.normal(size=(n,60,p))
    y=rng.normal(size=(n,60,5))
    w=rng.normal(size=(n,c,60))
    m=rng.normal(size=(n,c,2,60))
    z=rng.uniform(.3,.8,size=(n,c))
    z/=z.sum(axis=0)
    h=rng.normal(size=(n,c,2))
    h-=h.mean(axis=0)
    a=f.Problem(blocks,f.training(blocks,48.),x.swapaxes(1,2)@x,x.swapaxes(1,2)@y,
               np.square(y).sum(axis=1),w@x,np.einsum('gcjn,gnp->gcjp',m,x),
               z,h,w@y,np.einsum('gcjn,gnp->gcjp',m,y))
    split,total=part.pieces(a)
    _,diag=f.diagnose(a)
    np.testing.assert_allclose(total[1:],diag['prediction_score'],atol=1.e-9)
    np.testing.assert_allclose(split[0].sum(axis=-1),diag['prediction'])
    # Third interval spans radii 1.6 to 3.7. Refit with unequal training weights.
    direction=rng.normal(size=n)
    def value(w):
        mask=np.tile([2,3],4)+np.repeat(np.arange(4),2)*11
        beta=f.fit(a,w).beta[:,mask]
        v,k=a.maps(w)
        return (k[:,:,mask]@beta).sum(axis=0)
    eps=1.e-5
    dv=(value(1.+eps*direction)-value(1.-eps*direction))/(2.*eps)
    np.testing.assert_allclose(split[0,...,2],value(np.ones(n)),atol=1.e-10)
    np.testing.assert_allclose(dv,np.einsum('g,gcf->cf',direction,split[1:,...,2]),atol=1.e-8)


def test_paired_center():
    rng=np.random.default_rng(99671)
    x,y=rng.normal(size=(2,14,4,11,5))
    u=list(part.differences(dict(unit=x,outside=y)))
    assert len(u)==3*7*5
    row=[r for r in u if r['model']=='outside_change' and r['field']=='cib_change' and r['z0']==-1.][0]
    v=(y-x).mean(axis=1)
    true=v[:,0,3]-v[:,0,1]-v[:,1,3]+v[:,1,1]
    np.testing.assert_allclose([row['value'],row['se']],[true[0],part.s.se(true[1:])])
