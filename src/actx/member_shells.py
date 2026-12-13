"""Z33. Angular surface brightness columns for individual galaxy profiles."""
import ctypes as ct
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from . import pair_adjoint as a
from .geometry import car_xy,ARCMIN
from .compact import signature

cell=a.cell
ZEDGES=np.array([.4,.575,.75,.925,1.10])
RADII=np.array([.8,1.6,2.5,3.7,5.5,8.,12.,18.,26.,40.,60.])
WEIGHTS=['unit','weight']
SHAPE=(len(ZEDGES)-1,len(WEIGHTS),len(RADII))
NCOL=int(np.prod(SHAPE))
HEIGHT=48


@lru_cache(maxsize=1)
def native():
    f=a.p.grid.compile_local('member_shells').member_shells
    f.argtypes=[ct.c_int]*8+[ct.c_double]*2+[a.p.grid.F64]*3
    f.restype=ct.c_int
    return f


def stamp():
    return signature(Path(__file__),Path(__file__).with_suffix('.cpp'),
        Path(car_xy.__code__.co_filename),ZEDGES,RADII,WEIGHTS,HEIGHT)


def boundary(rad,n):
    val=np.asarray(rad,float)
    if val.ndim==1:
        val=np.broadcast_to(val,(n,len(val)))
    if (val.ndim!=2 or len(val)!=n or not 0<val.shape[1]<=32 or
         not np.isfinite(val).all() or np.any(val<=0.) or np.any(val>240.) or
         np.any(np.diff(val,axis=1)<=0.)):
        raise ValueError('angular shells')
    return np.ascontiguousarray(np.sin(.5*ARCMIN*val)**2)


@dataclass
class Layer:
    rows: np.ndarray
    edge: np.ndarray
    groups: int
    shape: tuple
    dec0: float

    @classmethod
    def make(cls,rows,rad,groups,shape,dec0):
        v=np.ascontiguousarray(rows,float)
        if (v.ndim!=2 or not 4<=v.shape[1]<=7 or len(v)>500000 or not np.isfinite(v).all()
             or not isinstance(groups,int) or not 1<=groups<=64 or (v[:,2]<0).any()
             or (v[:,2]>=groups).any() or not np.array_equal(v[:,2],np.floor(v[:,2]))
             or len(shape)!=2 or any(int(n)!=n or not 1<=n<=2048 for n in shape)):
            raise ValueError('catalog shape')
        return cls(v,boundary(rad,len(v)),groups,tuple(map(int,shape)),dec0)

    @property
    def channels(self):
        return self.groups*(self.rows.shape[1]-3)*self.edge.shape[1]

    def band(self,begin,height):
        ny,nx=self.shape
        n=len(self.rows)
        val=self.channels
        if (not 0<=begin<ny or not 0<height<=ny-begin or not 1<=val<=512 or
            self.edge.shape[0]!=n or self.rows.ndim!=2 or self.edge.ndim!=2 or
            (nx+1)*height*val>32000000):
            raise ValueError('stripe dimensions')
        buf=np.empty((height,nx+1,val))
        status=native()(n,ny,nx,begin,height,self.groups,self.rows.shape[1]-3,
            self.edge.shape[1],cell.STEP,self.dec0,self.rows,self.edge,buf)
        if status or not np.isfinite(buf).all():
            raise ArithmeticError(('nonfinite layer or geometry',status))
        np.testing.assert_allclose(buf[:,-1],0.,atol=2.e-9)
        return buf[:,:-1]


class Sources:
    """Index all optical positions, including sources that are ineligible as centers."""
    def __init__(self,h,tab,rad=RADII,zedge=ZEDGES):
        self.h=h
        self.nx=h['NAXIS1']
        if self.nx!=43200 or not np.isclose(h['CDELT2']*cell.DEG,cell.STEP):
            raise ValueError('geometry')
        v=self.vector=a.p.grid.points(tab.ra.values,tab.dec.values)
        self.tree=cKDTree(v)
        x,y=car_xy(h,tab.ra.values,tab.dec.values)
        self.rad=np.asarray(rad,float)
        self.edges=np.asarray(zedge,float)
        z=tab.z.values
        self.groups=len(zedge)-1
        g=np.searchsorted(zedge,z,side='right')-1
        if (g.min()<0 or g.max()>=self.groups or np.any(np.diff(zedge)<=0.)
            or not np.isfinite(z).all() or (tab.weight.values<=0.).any()):
            raise ValueError('population')
        self.rows=np.column_stack([x,y,g,np.ones(len(tab)),tab.weight.values])
        self.order=np.argsort(y,kind='stable')
        self.location=y[self.order]

    def select(self,patch):
        """A conservative rectangle around every requested pixel, unwrapped in RA."""
        y0,x0=patch.origin
        ny,nx=patch.flag.shape
        dr=self.rad[-1]*ARCMIN
        dmax=max(abs(patch.dec0),abs(patch.dec0+(ny-1)*cell.STEP))
        if dmax+dr>=1.25:
            raise ValueError('outside belt')
        margin=dr/cell.STEP+2.
        wide=margin/np.cos(dmax+dr)
        lo,hi=np.searchsorted(self.location,[y0-margin,y0+ny+margin])
        p=self.rows[self.order[lo:hi]]
        x=(p[:,0]-(x0+nx*.5)+self.nx*.5)%self.nx-self.nx*.5+nx*.5
        ok=(x>=-wide)&(x<nx+wide)
        v=p[ok]
        v[:,0]=x[ok]
        v[:,1]-=y0
        return Layer.make(v,self.rad,self.groups,(ny,nx),patch.dec0)

    def brute(self,patch,x,y):
        """Independent chord search on the full input and great-circle angles."""
        y0,x0=patch.origin
        lat=(y0+np.asarray(y)+1.-self.h['CRPIX2'])*self.h['CDELT2']
        ra=(x0+np.asarray(x)+1.-self.h['CRPIX1'])*self.h['CDELT1']
        u=a.p.grid.points(ra,lat)
        support=2.*np.sin(.5*self.rad[-1]*ARCMIN)
        index=self.tree.query_ball_point(u,support+1.e-10,return_sorted=True)
        idx=np.repeat(np.arange(len(u)),list(map(len,index)))
        chosen=np.concatenate(index).astype(int)
        v=self.vector[chosen]
        theta=np.arctan2(np.linalg.norm(np.cross(u[idx],v),axis=1),
                          np.einsum('ij,ij->i',u[idx],v))
        group=self.rows[chosen,2].astype(int)
        ring=np.searchsorted(self.rad*ARCMIN,theta,side='right')
        ok=ring<len(self.rad)
        result=np.zeros((len(u),self.groups,2,len(self.rad)))
        for j in range(2):
            np.add.at(result,(idx[ok],group[ok],j,ring[ok]),self.rows[chosen[ok],3+j])
        return result.reshape(len(u),-1)
