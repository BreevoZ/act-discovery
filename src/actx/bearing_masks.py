"""Z27e. Exact spherical mask pair checks through a complete rotation."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
from scipy.spatial import cKDTree
from . import cylinder_bearing as d,even_mask as em
from .compact import signature
from .pair_reference import cached
from .shell_data import stack

c,b,cx,m=d.c,d.b,d.cx,d.m
BASE=c.BASE/'direction'
ANGLES=np.arange(48)*7.5
MASKS=['usual','strict']
FIELDS=['any','linked','unlinked']
SHIFT=em.OFFSETS
NEAR=em.off.AMOUNTS[:5]


@lru_cache(maxsize=1)
def native():
    f=c.compile_local('bearing_masks').bearing_masks
    def buf(dtype):
        return np.ctypeslib.ndpointer(dtype,flags='C_CONTIGUOUS')
    f.argtypes=[ct.c_int]*3+[buf(np.uint16),buf(np.uint16),buf(np.int32),c.F64]+[ct.c_double]*3+[buf(np.uint8)]
    f.restype=ct.c_int
    return f


def shortcut(foot,src):
    """Integral image of rejected 8x8 tiles in either mask. A nonempty box triggers exact work."""
    ny,nx=foot.shape
    nx-=1
    if (nx%8 or foot.shape!=src.shape or foot.dtype!=np.uint16 or src.dtype!=foot.dtype
        or ((ny+7)//8)*(nx//8)>=2**30):
        raise ValueError('mask geometry')
    z=np.zeros(((ny+7)//8+1,nx//8+1),np.int32)
    for k in range(0,ny,8):
        bad=np.zeros(nx//8,bool)
        for v in (src,foot):
            bad|=(v[k:k+8,8::8]!=v[k:k+8,:-1:8]).any(axis=0)
        z[1+k//8,1:]=bad
    for i in [1,0]:
        np.cumsum(z,axis=i,dtype=np.int32,out=z)
    return z


class Masks:
    def __init__(self,header,foot,src):
        self.header=header
        self.ny,self.nx=header['NAXIS2'],header['NAXIS1']
        if foot.shape!=(self.ny,self.nx+1) or not np.isclose(header['CDELT1'],-header['CDELT2']):
            raise ValueError('mask dimensions')
        self.step=np.deg2rad(header['CDELT2'])
        self.foot=foot
        self.src=src
        self.table=shortcut(foot,src)

    def flags(self,ra,dec,verify=False):
        x,y=em.geometry.car_xy(self.header,ra,dec)
        points=np.ascontiguousarray(np.column_stack([x.ravel(),y.ravel(),np.deg2rad(dec.ravel())]))
        flag=np.empty(x.shape,np.uint8)
        if len(points)>2**30 or x.shape!=dec.shape or len(points)==0:
            raise ValueError('spherical sites')
        rc=native()(len(points),self.ny,self.nx,self.foot,self.src,self.table,points,
                em.masks.RADIUS*c.ARCMIN,em.masks.WIDE*c.ARCMIN,self.step,flag)
        if rc or (flag>2).any():
            raise ArithmeticError(('clearance',rc))
        if verify:
            ix=np.linspace(0,flag.size-1,min(flag.size,1024),dtype=int)
            def checks(table,radius):
                return em.cap_mask.caps(table,self.header,ra.ravel()[ix],dec.ravel()[ix],radius)
            reference=checks(self.foot,em.masks.WIDE)*(
                checks(self.src,em.masks.RADIUS).astype(int)+checks(self.src,em.masks.WIDE))
            np.testing.assert_array_equal(flag.ravel()[ix],reference)
        return flag


def rotate(tab,angle):
    """Evaluate all ten signed longitude displacements and preserve their radial distances."""
    az=SHIFT*c.ARCMIN
    lat=np.deg2rad(tab.dec.values[:,None])
    phi=np.deg2rad(angle)
    cc,ss=np.cos(lat),np.sin(lat)
    north=ss*cc*(1.-np.cos(az))
    east=cc*np.sin(az)
    along=cc*cc*np.cos(az)+ss*ss
    v=east*np.cos(phi)-north*np.sin(phi)
    u=north*np.cos(phi)+east*np.sin(phi)
    ra=tab.ra.values[:,None]+np.rad2deg(np.arctan2(v,cc*along-ss*u))
    dec=np.rad2deg(np.arcsin(np.clip(ss*along+cc*u,-1.,1.)))
    return ra%360.,dec


def hits(tab,tree,z):
    """A sparse catalog on a dense set of bearings. Compare azimuth to exact cap endpoints."""
    i,j,beta,phase,link,ring=d.candidates(tab,tree,z)
    dec=np.deg2rad(tab.dec.values)
    result=np.zeros((len(ANGLES),len(tab),len(SHIFT),2),bool)
    for k,amount in enumerate(SHIFT):
        az=amount*c.ARCMIN
        delta=2.*np.arcsin(np.cos(dec)*np.sin(.5*abs(az)))
        valid=abs(beta-delta[i])<=d.TAU+1.e-14
        ix=i[valid]
        prob=d.fraction(beta[valid],delta[ix])
        phi=np.arctan2(np.sin(dec[ix])*(1.-np.cos(az)),np.full(len(ix),np.sin(az)))/(2.*np.pi)
        angle=phase[valid]-phi
        h,r=np.nonzero(abs((angle[None,:]-ANGLES[:,None]/360.+.5)%1.-.5)<.5*prob[None,:])
        good=link[valid][r]
        result[h,ix[r],k,0]=True
        result[h[good],ix[r[good]],k,1]=True
    return result


def direct(ra,dec,tree,z,galaxy_z):
    v=c.points(ra.ravel(),dec.ravel())
    a=cKDTree(v).sparse_distance_matrix(tree,2.*np.sin(d.TAU/2.),output_type='ndarray')
    i,j=a['i'],a['j']
    y=np.zeros((len(v),2),bool)
    y[i,0]=True
    red=galaxy_z[i//ra.shape[1]]
    h=abs(red-z[j])<.03*(1.+red)
    y[i[h],1]=True
    return y.reshape(ra.shape+(2,))


def sample(tab,t,x,flags,events):
    n=np.zeros((2,2),int)
    p=np.zeros((2,4))
    num=np.zeros((2,4,3))
    counts=np.zeros((2,3))
    for h in range(2):
        ok=flags>h
        use=em.eligibility(ok)
        if h:
            use&=tab.strict.values
        if use.sum()<c.MIN:
            continue
        good=ok[use,::2]&ok[use,1::2]
        net,p[h],_=m.projection(tab.iloc[use],t[use],x[use],'main')
        n[h]=use.sum(),good.sum()
        weight=good/good.sum(axis=1)[:,None]
        portions=events[use].reshape(use.sum(),5,2,2).mean(axis=2)
        hit=np.einsum('ij,ijk->ik',weight,portions)
        y=np.column_stack([hit,hit[:,0]-hit[:,1]])
        num[h]=net.T@y
        counts[h]=y.sum(axis=0)
    return n,p,num,counts


def area(tab,t,x,old,masks,tree,z):
    events=hits(tab,tree,z)
    results=[]
    check=int(tab.block.iloc[0]%len(ANGLES))
    for j,angle in enumerate(ANGLES):
        ra,dec=rotate(tab,angle)
        f=masks.flags(ra,dec,verify=j==check)
        if j==0:
            np.testing.assert_equal(f,old)
        if j==check:
            idx=np.linspace(0,len(t)-1,min(len(t),180),dtype=int)
            np.testing.assert_equal(events[j,idx],direct(ra[idx],dec[idx],tree,z,tab.z.values[idx]))
        results.append(sample(tab,t,x,f,events[j]))
    size,power,num,counts=map(np.stack,zip(*results))
    return dict(block=tab.block.iloc[0],size=size,power=power,num=num,counts=counts,
             mask_test=min(1024,len(t)*10),catalog_test=min(len(t),180)*10)


def mask_inputs():
    f,foot,h,src=em.load()
    return Masks(f,foot,src)


def collect(tag,masks=None):
    start=monotonic()
    full,idx,tab,t,block=b.d.populations(tag)
    cat=b.d.cp.Catalogs.read()
    foot,src=em.masks.load(tag,full)
    old=np.where(foot[idx,1:11]>0,src[idx,1:11],0).astype(np.uint8)
    tree=cKDTree(cat.xy)
    x=c.evaluate(t)
    stamp=signature(Path(__file__),Path(__file__).with_suffix('.cpp'),*[Path(v.__file__) for v in (
               d,b,cx,m,b.d,b.d.pv,em,em.geometry,em.cap_mask,em.masks)],em.DATA/'checksums.json',
               c.key(tag),idx,tab.ra.values,tab.dec.values,tab.z.values,tab.chi.values,tab.kind.values,
               tab.strict.values,block,t,x,cat.xy,cat.z,old,ANGLES,MASKS,FIELDS,SHIFT)
    by=tab.groupby('block').indices
    parts=[]
    native()
    with ThreadPoolExecutor(max_workers=4) as pool:
        for first in range(0,len(block),c.BATCH):
            ids=block[first:first+c.BATCH]
            def build():
                nonlocal masks
                if masks is None:
                    masks=mask_inputs()
                def job(cell):
                    ix=by[cell]
                    return area(tab.iloc[ix],t[ix],x[ix],old[ix],masks,tree,cat.z)
                data=stack(list(pool.map(job,ids)))
                print(tag,first+len(ids),len(block),round(monotonic()-start,1),flush=True)
                return data
            parts.append(cached(BASE/tag/f'{first:04d}.npz',signature(stamp,ids),build))
    data={k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
    np.testing.assert_equal(data['block'],block)
    n=data['size'][...,0]
    if ((n[:,:,1]>n[:,:,0]).any() or (data['power'][n==0]!=0.).any() or
            (data['power'][n>0]<=0.).any() or not all(np.isfinite(a).all() for a in data.values())):
        raise ArithmeticError('mask summaries')
    print(tag,'verified',data['mask_test'].sum(),data['catalog_test'].sum(),flush=True)
    return data,masks


if __name__=='__main__':
    masks=None
    for tag in cx.TAGS:
        _,masks=collect(tag,masks)
