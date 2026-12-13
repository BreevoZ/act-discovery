"""Z26. Finite cylindrical neighbor statistics for ACT galaxy positions."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from . import velocity_data as vd,conditional_data as cd,slice_shape as ss,linear
from .compact import signature,write_csv
from .geometry import ARCMIN
from .selection_rings import points,xyz
from .fetch import DATA
from .pair_reference import cached,check_inputs
from .sky_basis import compile_local,F64

R,L,ANGLE=12.,24.,3.
MIN=120
TAGS=list(vd.PIVOT)
BASE=vd.FOLDER/'compact'/'cylinder'
OUT=vd.OUT
COLS=['count','mean_u','mean_v','sum_u2','sum_v2','cov','core','signed','weight']
BATCH=12


@lru_cache(maxsize=1)
def native():
    fn=compile_local('cylinder').cylinder
    fn.argtypes=[ct.c_int]*5+[ct.c_double]*5+[F64,F64,ss.I64,F64]
    fn.restype=ct.c_int
    return fn


def coords(t):
    x=points(t.ra.values,t.dec.values)
    v=np.ascontiguousarray(np.c_[x,t.chi.values,t.id.values,t.weight.values],float)
    if (not np.isfinite(v).all() or (v[:,3]<=0.).any() or (v[:,5]<=0.).any() or
        not t.id.is_unique or abs(v[:,4]).max()>2**52 or (v[:,4]!=np.floor(v[:,4])).any()):
        raise ValueError('catalog columns')
    return v


class Grid:
    def __init__(self,ref,minimum,radius=R,length=L):
        v=coords(ref)
        if not (1.<minimum<1.e4 and 0.<length<1.e3 and 0.<radius<1.e3):
            raise ValueError('grid geometry')
        # Squared 3D separation is delta_chi^2 + (chi_neighbor/chi_center) b^2.
        self.step=np.hypot(length,radius*np.sqrt(1.+length/minimum))*(1.+1.e-8)
        self.zero=v[:,3].max()+2.*self.step
        self.side=int(np.ceil(2.*self.zero/self.step))
        self.radius=radius
        self.length=length
        if not 1<=self.side<=400:
            raise ValueError('index memory')
        x=np.floor((v[:,:3]*v[:,3:4]+self.zero)/self.step).astype(np.int64)
        if x.min()<0 or x.max()>=self.side:
            raise ArithmeticError('Cartesian grid')
        labels=(x[:,0]*self.side+x[:,1])*self.side+x[:,2]
        del x
        self.ptr=np.zeros(self.side**3+1,np.int64)
        np.cumsum(np.bincount(labels,minlength=self.side**3),out=self.ptr[1:])
        self.points=v[np.argsort(labels,kind='stable')]

    def evaluate(self,tab,angle=ANGLE,workers=4,same=True):
        p=coords(tab)
        if (not (0.<=angle<180.) or len(p)>=2**31 or len(self.points)>=2**31 or
            (abs(p[:,:3])*p[:,3:4]>=self.zero).any() or workers not in range(1,9)):
            raise ValueError('position range')
        inner=(2.*np.sin(.5*angle*ARCMIN))**2
        out=np.zeros((len(p),len(COLS)))
        rc=native()(len(p),len(self.points),self.side,workers,int(same),self.step,self.zero,
                    self.radius,self.length,inner,p,self.points,self.ptr,out)
        n=out[:,0]
        if (rc or not np.isfinite(out).all() or (n<0.).any() or
            (out[:,1:3]>1.+1.e-12).any() or (out[:,1:5]< -1.e-10).any()
            or (abs(out[:,7])>n).any() or (out[n==0.,8]!=0.).any()):
            raise ArithmeticError(('center membership',rc))
        return out


def brute(target,src,radius=R,length=L,angle=ANGLE,same=True):
    """Independent radial preselection and atan2 great-circle computation."""
    chi=target[3]
    t=src[abs(src[:,3]-chi)<length]
    if same:
        t=t[t[:,4]!=target[4]]
    v=target[:3]
    sep=np.arctan2(np.linalg.norm(np.cross(t[:,:3],v),axis=1),t[:,:3]@v)
    b=2.*chi*np.sin(.5*sep)
    a=2.*chi*np.sin(.5*angle*ARCMIN)
    use=(b>=a)&(b<radius)
    result=np.zeros(len(COLS))
    result[6]=np.count_nonzero(b<a)
    if use.any():
        x=(b[use]**2-a*a)/(radius**2-a*a)
        y=(chi-t[use,3])/length
        z=abs(y)
        u=x-x.mean()
        v=z-z.mean()
        result[:6]=len(x),x.mean(),z.mean(),u@u,v@v,u@v
        result[7:]=np.sign(y).sum(),t[use,5].sum()
    return result


def sources(tag):
    check_inputs([tag+'_'+suffix for suffix in ['ngc','sgc']])
    tab=vd.catalog(tag)
    tab['chi']=linear.radial()(tab.z.values)
    return tab


def clearance(tab,tag,length=L):
    lo,hi=linear.radial()(cd.DOMAIN[tag])
    return (tab.chi.values>=lo+length)&(tab.chi.values<=hi-length)


def inputs(tag):
    full=vd.sample(tag)
    eligible=clearance(full,tag)
    selection=np.flatnonzero(eligible)
    a=full.iloc[selection].reset_index(drop=True)
    return full,selection,a


def key(tag):
    return signature(Path(__file__),Path(__file__).with_suffix('.cpp'),
         *[Path(m.__file__) for m in (vd,cd,linear)],Path(points.__code__.co_filename),
         DATA/'checksums.json',Path(xyz.__code__.co_filename),
         vd.path(tag),tag,COLS,ANGLE,R,L,BATCH)


def audit(tab,grid,values,limit=5):
    n=values[:,0]
    idx=np.unique(np.r_[np.linspace(0,len(tab)-1,limit,dtype=int),np.argmax(n)])
    sample=coords(tab.iloc[idx])
    result=np.stack([brute(x,grid.points,grid.radius,grid.length) for x in sample])
    np.testing.assert_allclose(result,values[idx],rtol=1.e-10,atol=2.e-10)
    return len(sample),abs(result-values[idx]).max(axis=0)


def collect(tag):
    start=monotonic()
    full,selection,tab=inputs(tag)
    stamp=key(tag)
    by=tab.groupby('block').indices
    blocks=np.array(sorted(by))
    matrix=np.zeros((len(tab),len(COLS)))
    audit_n=0
    error=np.zeros(len(COLS))
    grid=None
    for first in range(0,len(blocks),BATCH):
        group=blocks[first:first+BATCH]
        idx=np.concatenate([by[b] for b in group])
        def build():
            nonlocal grid
            if grid is None:
                grid=Grid(sources(tag),tab.chi.min())
            target=tab.iloc[idx]
            out=grid.evaluate(target)
            count,mx=audit(target,grid,out)
            print(tag,first+len(group),len(blocks),len(target),int(out[:,0].max()),
                  round(monotonic()-start,1),flush=True)
            return dict(block=group,values=out,count=count,error=mx)
        z=cached(BASE/tag/f'optical_{first:04d}.npz',signature(stamp,group,idx),build)
        np.testing.assert_array_equal(z['block'],group)
        matrix[idx]=z['values']
        audit_n+=int(z['count'])
        error=np.maximum(error,z['error'])
    if audit_n<1 or not np.isfinite(matrix).all() or matrix[:,0].max()>ss.LIMIT:
        raise ArithmeticError('invalid shape bounds')
    return full,selection,tab,matrix,audit_n,error


def subset(tab,t,min_n=3,mask=None,minimum=MIN):
    use=(t[:,0]>=min_n)&(t[:,3]>0.)&(t[:,4]>0.)
    if mask is not None:
        use&=mask
    b=tab.block.to_numpy()
    ids,inv=np.unique(b,return_inverse=True)
    inv=inv.ravel()
    count=np.bincount(inv[use],minlength=len(ids))
    keep=use&(count[inv]>=minimum)
    return keep,ids[count>=minimum]


def evaluate(t):
    n=t[:,0].astype(np.int64)
    if (n<2).any() or not np.array_equal(n,t[:,0]):
        raise ValueError('invalid neighbors')
    return ss.scores(n,t[:,1:3]*n[:,None],t[:,3:6])


def summary(tag):
    full,selection,tab,t,audit_n,error=collect(tag)
    keep,block=subset(tab,t)
    a=tab.loc[keep].reset_index(drop=True)
    y=t[keep]
    n=y[:,0]
    shape=evaluate(y)
    corr=np.corrcoef(shape.T)
    record=dict(survey=tag,total=len(full),edges=len(full)-len(tab),below=(t[:,0]<3).sum(),
       degenerate=((t[:,0]>=3)&((t[:,3]<=0.)|(t[:,4]<=0.))).sum(),n=len(y),areas=len(block),
       strict=a.strict.sum(),minimum=a.groupby('block').size().min(),total_hits=n.sum(),
       count_mean=n.mean(),count_med=np.median(n),p95=np.quantile(n,.95),p99=np.quantile(n,.99),
       maximum=n.max(),u=y[:,1].mean(),v=y[:,2].mean(),uv=corr[0,1],uj=corr[0,2],vj=corr[1,2],
       direct=audit_n,max_count=error[0],max_difference=error.max())
    groups=[]
    bands=[(3,5),(5,10),(10,20),(20,40),(40,np.inf),(3,np.inf)]
    for lo,hi in bands:
        use=(n>=lo)&(n<hi)
        if not use.any():
            continue
        for j,name in enumerate('UVJ'):
            z=shape[use,j]
            groups.append(dict(survey=tag,lo=lo,hi=hi,term=name,n=len(z),mean=z.mean(),
                   rms=np.sqrt(z@z/len(z)),sd=z.std(),minimum=z.min(),p01=np.quantile(z,.01),
                   median=np.median(z),p99=np.quantile(z,.99),maximum=z.max(),tail=(abs(z)>4.).mean()))
    return record,groups


def run():
    rows=[]
    groups=[]
    for tag in TAGS:
        r,q=summary(tag)
        rows.append(r)
        groups.extend(q)
    print(pd.DataFrame(rows).round(6).to_string(index=False))
    write_csv(OUT/'cylinder_design.csv',pd.DataFrame(rows))
    write_csv(OUT/'cylinder_optical.csv',pd.DataFrame(groups))


if __name__=='__main__':
    run()
