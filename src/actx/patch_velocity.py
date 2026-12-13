"""Z22. Angular fixed effects on an irregular set of aperture measurements."""
from itertools import product
import numpy as np

SIZES=(60.,30.,15.,7.5)
GRIDS=[(w,off) for w in SIZES for off in (0.,.5)]
PRIMARY=GRIDS.index((15.,0.))
WAVE=np.array([7.5,15.,30.,60.,120.,240.])
SEED=693034
DIRECTIONS=32


def design(a):
    """Z1 nuisance span. Changing the intercept and origin has no effect on the span."""
    def indicators(values):
        inv=np.unique(values,return_inverse=True)[1].ravel()
        return np.eye(inv.max()+1)[inv,1:]
    x=np.deg2rad(a.ra.values)
    cen=np.angle(np.exp(1j*x).mean())
    dra=np.rad2deg(np.angle(np.exp(1j*(x-cen))))*np.cos(np.deg2rad(a.dec.mean()))
    return np.column_stack([np.ones(len(a)),indicators(np.floor(a.chi.to_numpy()/50.)),
                 dra,a.dec.to_numpy()-a.dec.mean(),indicators(a.kind.to_numpy())])


def unit_position(a,block):
    """Continuous coordinates on [0,1)^2 within the actual 6-degree region."""
    band=block//1000
    lat=(band+.5)*6.-90.
    nlon=max(1,int(np.rint(60*np.cos(np.deg2rad(lat)))))
    x=(a.ra.to_numpy()%360.)*nlon/360.-block%1000
    y=(a.dec.to_numpy()+90.)/6.-band
    u=np.column_stack([x,y])
    if not (np.isfinite(u).all() and u.min()>=-1.e-11 and u.max()<=1.+1.e-11):
        raise ValueError('wrong region')
    return u.clip(0.,np.nextafter(1.,0.))


def patch(u,width,offset):
    side=round(360./width)
    if (side<1 or not np.isclose(side*width,360.) or offset not in (0.,.5) or
        u.ndim!=2 or u.shape[1]!=2 or not np.isfinite(u).all() or (u<0.).any() or (u>=1.).any()):
        raise ValueError('grid')
    x,y=np.floor(u*side+offset).astype(np.int64).T
    k=side+int(offset>0)
    return x+k*y,k*k


def residual(z,q):
    if (z.ndim!=2 or q.shape!=(len(z),) or not len(z)
            or not np.isfinite(z).all() or not np.isfinite(q).all()):
        raise ValueError('projection')
    beta,_,rank,_=np.linalg.lstsq(z,q,rcond=1.e-10)
    out=q-z@beta
    if abs(z.T@out).max(initial=0.)>1.e-9*len(out):
        raise ArithmeticError('design leakage')
    return out,rank


def project(z,q0,group,count):
    """Annihilate patch means and Z. q0 must already be orthogonal to Z."""
    if group.shape!=(len(z),) or count<1 or (group<0).any() or (group>=count).any():
        raise ValueError('patch labels')
    n=np.bincount(group,minlength=count)
    v=np.column_stack([q0,z])
    sums=np.zeros((count,v.shape[1]))
    np.add.at(sums,group,v)
    centered=v-sums[group]/n[group,None]
    r,rank=residual(centered[:,1:],centered[:,0])
    if (abs(np.bincount(group,weights=r)).max()>1.e-7 or
        abs(z.T@r).max(initial=0.)>1.e-8*len(z) or
        abs((q0-r)@r)>1.e-8*len(z)):
        raise ArithmeticError('fixed effects')
    patch_norm=np.sum(sums[:,0]**2/np.maximum(n,1))
    if patch_norm+r@r>q0@q0+1.e-8*len(z):
        raise ArithmeticError('incompatible subspaces')
    return r,n,sums[:,0],patch_norm,rank


def fourier(unit):
    """Restriction of 3D plane waves to the sphere. Use common directions and phases."""
    rng=np.random.default_rng(SEED)
    modes=rng.normal(size=(DIRECTIONS,3))
    modes/=np.linalg.norm(modes,axis=1)[:,None]
    field=(unit@modes.T)[:,None,:]*(2.*np.pi/np.deg2rad(WAVE/60.))[None,:,None]
    return np.stack([np.cos(field),np.sin(field)],axis=-1).reshape(len(unit),-1)


def inverse(s):
    if (s.ndim!=2 or s.shape[0]!=s.shape[1] or not s.size or
        not np.isfinite(s).all() or not np.allclose(s,s.T,rtol=1.e-10,atol=1.e-13)):
        raise ValueError('metric')
    eig=np.linalg.eigvalsh(s)
    if eig.min()<=1.e-10*eig.max():
        raise ValueError('insufficient rank')
    return np.linalg.inv(s)


def box(s,center,half):
    """Minimize the squared joint amplitude over a closed product of intervals."""
    precision=inverse(s)
    n=len(s)
    if not (center.shape==half.shape==(n,) and n<=6 and np.isfinite(center).all()
            and np.isfinite(half).all() and (half>=0).all()):
        raise ValueError('bounds')
    best=np.inf
    arg=None
    for a in product((-1.,0.,1.),repeat=n):
        flag=np.array(a)
        bound=flag!=0
        b=(center+flag*half).copy()
        if (~bound).any():
            q=precision[~bound]
            b[~bound]=np.linalg.solve(q[:,~bound],-(q[:,bound]@b[bound]))
            if (abs(b[~bound]-center[~bound])>half[~bound]+1.e-12).any():
                continue
        value=b@precision@b
        if value<best:
            best,arg=value,b
    if arg is None:
        raise ArithmeticError('empty box')
    return np.sqrt(max(best,0.)),arg
