"""W4d. Plane-parallel redshift slabs and matched, finite-volume Poisson-lognormal experiments."""
from functools import lru_cache
import ctypes as ct
import numpy as np
from scipy.fft import rfftn,irfftn
from .linear import growth,hubble,radial,power,C
from .edge_accumulate import compile_local,F64,I64,xyz,rejected
from .edge_project import Projection,EDGES,ARCMIN
from .dual_fields import Radial,REMOTE,DISTANT,FILTERS

D=4.
SIGMA=5.
SHAPE=(128,128,320)
MODELS=dict(red=(.4,.8,.60,2.,4600),overlap=(.8,1.1,.95,2.,3600),
            emission=(1.1,1.6,1.35,1.2,5350))
ANGLES=np.ascontiguousarray((2.*np.sin(ARCMIN*EDGES[:-1]/2.))**2)
FILTER=np.ascontiguousarray(FILTERS[:,1:])


@lru_cache(maxsize=1)
def native():
    lib=compile_local('slab')
    i=ct.c_int
    lib.slab_moments.argtypes=[i]*2+[F64]*4+[I64,F64]
    lib.slab_moments.restype=i
    lib.slab_grid.argtypes=[i]*6+[F64]*4+[I64]+[F64]*4
    lib.slab_grid.restype=i
    return lib


def window(p,cell,shape,q,h,a):
    H=np.zeros((*shape[:2],h.shape[1]))
    L=np.zeros(shape[2])
    status=native().slab_grid(len(p),len(ANGLES),*map(int,shape),h.shape[1],p,ANGLES,REMOTE,q.c,
            np.ascontiguousarray(cell,np.int64),np.ascontiguousarray(h),np.ascontiguousarray(a),H,L)
    if status or abs(L.sum())>1.e-8 or abs(H.sum(axis=(0,1))).max()>1.e-8:
        raise ValueError('Inconsistent lattice offsets')
    return H,L


def measure(x,t,cell=None,shape=None):
    n=len(x)
    if not (x.shape==(n,3) and t.shape==(n,) and np.isfinite(x).all() and n>100):
        raise ValueError('Invalid directions')
    Q=Radial(t,None,np.ones(n),None,REMOTE,DISTANT)
    p=np.ascontiguousarray(np.c_[x,t,Q.a],float)
    m=len(ANGLES)
    D=np.zeros((n,m),np.int64)
    hist=np.zeros((m,1))
    code=native().slab_moments(n,m,p,ANGLES,REMOTE,Q.c,D,hist)
    if code:
        raise ValueError('Moment calculation failed')
    P=Projection(D,rejected(x,None))
    h,a=P.weights(FILTER)
    score=P.project(hist,Q.vertex(P.bad))
    y=Q.dim*(h.T@score[:,0])
    V=Q.dim*Q.norm[0,0]*(FILTER.T@h)
    if cell is None:
        return y,V
    if cell.shape!=(n,3):
        raise ValueError('Mismatched cells')
    return y,V,window(p,cell,shape,Q,h,a)


def locations(rng,intensity):
    """Poisson points in a grid of voxels of arbitrary expected counts."""
    mass=np.cumsum(intensity,dtype=np.float64)
    n=rng.poisson(mass[-1])
    selected=np.searchsorted(mass,rng.random(n)*mass[-1],side='right')
    cell=np.column_stack(np.unravel_index(selected,intensity.shape))
    return cell,cell+rng.random(cell.shape)


def transfer(shape=SHAPE,d=D,sigma=SIGMA):
    """Wavenumber grid and square root of the linear power per cell for white noise."""
    axes=[2.*np.pi*np.fft.fftfreq(length,d) for length in shape[:2]]
    kz=2.*np.pi*np.fft.rfftfreq(shape[2],d)
    k2=axes[0][:,None,None]**2+axes[1][None,:,None]**2+kz**2
    k2[0,0,0]=1.
    mu2=kz**2/k2
    p=np.sqrt(power(np.sqrt(k2))/d**3)*np.exp(-.25*k2*sigma*sigma)
    p[0,0,0]=0.
    return p,mu2


class Slab:
    def __init__(self,config):
        self.name=config
        lo,hi,z,b,n=MODELS[config]
        self.n=n
        self.z=z
        self.t=np.log1p(z)
        self.distance=radial()(z)
        self.dchi=C*(1.+z)/hubble(z)
        width=int(np.rint(self.distance*np.pi/(30.*D)))
        depth=int(np.rint(self.dchi*(np.log1p(hi)-np.log1p(lo))/D))
        self.shape=(width,width,depth)
        start=(np.array(SHAPE)-self.shape)//2
        assert (start>0).all()
        self.slices=tuple(slice(s,s+m) for s,m in zip(start,self.shape))
        p,mu2=transfer()
        g,f=growth(z)
        self.W=[g*b*p,g*p*(b+f*mu2)]
        self.variance=[]
        cov=[]
        for w in self.W:
            v=irfftn(w*w,s=SHAPE,workers=1)
            self.variance.append(v[0,0,0])
            # Relative offsets can approach a slab width in each direction.
            cov.append(v[:width,:width,:depth].copy())
        self.linear=np.stack(cov)
        self.exact=np.expm1(self.linear)

    def directions(self,y):
        a=(y-np.asarray(self.shape)*.5)*D
        x=xyz(np.rad2deg(a[:,0]/self.distance),np.rad2deg(a[:,1]/self.distance))
        t=self.t+a[:,2]/self.dchi
        return x,t

    def uniform(self,rng):
        cell=rng.integers(0,self.shape,size=(self.n,3))
        pos=cell+rng.random(cell.shape)
        y,V,(H,L)=measure(*self.directions(pos),cell,self.shape)
        def predict(cov):
            return (cov@L).reshape(2,-1)@H.reshape(-1,H.shape[-1])
        return y,V,predict(self.linear),predict(self.exact)

    def intensity(self,rng):
        noise=rng.standard_normal(SHAPE)
        field=rfftn(noise,workers=1,overwrite_x=True)
        values=[]
        for w,v in zip(self.W,self.variance):
            grid=irfftn(field*w,s=SHAPE,workers=1,overwrite_x=True)
            data=grid[self.slices]
            values.append(self.n/np.prod(self.shape)*np.exp(data-.5*v))
        return values

    def simulate(self,rng):
        values=self.intensity(rng)
        base=np.minimum(*values)
        _,shared=locations(rng,base)
        out=[]
        for v in values:
            _,rest=locations(rng,v-base)
            pos=np.concatenate((shared,rest))
            y,V=measure(*self.directions(pos))
            out.append(np.r_[len(pos),len(shared),v.sum(),y,np.diag(V)])
        return np.stack(out)

