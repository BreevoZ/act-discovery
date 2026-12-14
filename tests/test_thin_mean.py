import numpy as np
import pytest
from actx import thin_mean as m


def data(seed=1039):
    rng=np.random.default_rng(seed)
    shape=(18,23)
    n=9
    flag=rng.choice([0,1,2],shape,p=[.15,.55,.30]).astype(np.uint8)
    patch=m.k.cell.Patch(None,None,.35,flag,None)
    pos=rng.uniform(-7,25,(n,2))
    rows=np.column_stack([pos,rng.integers(0,m.G,n),rng.choice(18,n,replace=False),
                           rng.uniform(.6,4.,n),np.arange(n)+2260,m.k.directions(patch,pos)])
    return patch,rows,rng


@pytest.mark.parametrize('mask',[0,1])
def test_gram_against_dense_spherical_design(mask):
    patch,rows,rng=data()
    ny,nx=patch.flag.shape
    core=rng.random((ny,nx))>.22
    u=m.planes(patch,core)
    planes=u.reshape(ny*nx,2,3)[:,mask]
    y,x=np.indices((ny,nx))
    basis=np.stack([np.ones_like(x),(x-(nx-1)*.5)/nx,(y-(ny-1)*.5)/ny],axis=-1).reshape(-1,3)
    keep=(patch.flag==1 if mask else patch.flag>0)&core
    area=np.cos(patch.dec0+y*m.k.cell.STEP)*m.k.cell.STEP**2
    weights=(area*keep).ravel()
    np.testing.assert_allclose(planes,weights[:,None]*basis,atol=1.e-17)
    bb=planes.T@basis
    val=m.k.sky_sum(patch,rows,u).reshape(len(rows),m.R,2,3)[:,:,mask]
    gram=m.global_gram(m.self_gram(rows,val,bb))
    v=m.k.patch_vectors(patch)
    projector=np.diag(weights)-planes@np.linalg.inv(bb)@planes.T
    truth=np.zeros_like(gram)
    first=np.zeros((len(gram),3))
    for row in rows:
        angle=m.k.separation(row[6:],v)
        ring=np.searchsorted(m.sh.RADII*m.k.ARCMIN,angle,side='right')
        design=np.zeros((len(v),*m.sh.SHAPE))
        for j in np.flatnonzero(ring<m.R):
            design[j,int(row[2]),:,ring[j]]=[1.,row[4]]
        b=design.reshape(len(v),-1)
        truth+=b.T@projector@b
        first+=b.T@planes
    np.testing.assert_allclose(gram,truth,atol=2.e-17)
    np.testing.assert_allclose(m.aggregate(rows,val),first,atol=2.e-17)


def test_ordered_and_missing_sources():
    patch,rows,rng=data(1992)
    scale=rng.uniform(1.,4.,m.N)
    sky=rng.normal(size=(len(rows),m.R,m.N,2))
    records=[]
    brute=np.zeros((7,m.N,2,*m.sh.SHAPE))
    for h in range(len(brute)):
        src=np.zeros((18,9))
        ids=src[:,3]=rng.permutation(18)
        v=rng.normal(size=(18,m.N,2,2))
        v[:,:,0]=v[:,:1,0]
        v[:,m.CASES.index('mask5')]=v[:,m.CASES.index('select5')]
        v[rng.random(len(v))<.35]=0.
        if h in (0,3):
            v*=0.
        records.append(m.p.encode(src,v))
        for i,r in enumerate(rows):
            idx=np.flatnonzero(ids==r[3])[0]
            for c in range(m.N):
                x=v[idx,c]@sky[i,:,c].T/scale[c]
                brute[h,c,:,int(r[2]),0]+=x
                brute[h,c,:,int(r[2]),1]+=r[4]*x
    which,result=m.interactions(rows,sky,records,scale,18)
    use=which>=0
    allareas=np.zeros((7,*result.shape[1:]))
    allareas[which[use]]=result[use]
    np.testing.assert_allclose(brute.reshape(allareas.shape),allareas,atol=1.e-12)
    assert not result[~use].any() and use.sum()<=5
    with pytest.raises(ArithmeticError):
        m.interactions(rows,sky,records*(m.PAD+1),scale,18)


def test_bad_dimensions_and_blank():
    _,rows,_=data()
    with pytest.raises(ValueError):
        m.aggregate(rows,np.zeros((1,m.R)))
    with pytest.raises(ValueError):
        m.self_gram(rows,np.zeros((len(rows),m.R,2)),np.eye(3))
    with pytest.raises(ValueError):
        m.global_gram(np.eye(3))
    v=np.zeros((0,m.R,3))
    assert not m.self_gram(rows[:0],v,np.zeros((3,3))).any()
    assert not m.aggregate(rows[:0],v).any()
