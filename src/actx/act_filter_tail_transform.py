"""Z124. Compress pair separations once, preserving every degree in a long transform."""
import ctypes as ct
from functools import lru_cache
from math import factorial
import numpy as np
from . import act_filter_tail as t
from .sky_basis import compile_local,F64

a,f,k=t.a,t.f,t.k
GROUPS=5
FIELDS=4
COUNT=14336


@lru_cache(maxsize=1)
def functions():
    lib=compile_local('angular_moments')
    i=ct.c_int
    pair=lib.pair_moments
    pair.argtypes=[i,F64,F64,i,i,i,i,F64]
    pair.restype=i
    project=lib.legendre_sums
    project.argtypes=[i,F64,F64,i,i,i,F64]
    project.restype=i
    return pair,project


def radial_grid(count,order,step):
    if not (2<=count<=25000 and 4<=order<=32 and 1.<=step<=8.):
        raise ValueError('angular approximation')
    cells=int(np.ceil(np.pi*count/step))
    phase=np.pi*(np.arange(order)+.5)/order
    scale=np.pi/cells
    angles=(np.arange(cells)[:,None]+.5*(1.+np.cos(phase)))*scale
    basis=(2./order)*np.cos(np.outer(phase,np.arange(order)))
    basis[:,0]*=.5
    # Legendre Fourier coefficients are nonnegative and sum to one at zero.
    per_pair=2.*(scale*(count-1)/4.)**order/factorial(order)
    return np.cos(angles),basis,per_pair


def transform(loc,y,count,order=20,step=4.,threads=5):
    if (y.shape!=(len(loc),FIELDS) or loc.shape!=(len(y),2) or len(y)<2 or
            len(y)>200000 or not 1<=threads<=GROUPS or not np.isfinite(loc).all() or
            not np.isfinite(y).all()):
        raise ValueError('pair arrays')
    pair,project=functions()
    z=np.ascontiguousarray(t.xyz(loc),float)
    y=np.ascontiguousarray(y,float)
    x,mat,err=radial_grid(count,order,step)
    diag=np.sum(y*y,axis=0)
    if np.min(diag)<=0.:
        raise ValueError('empty field')
    out=np.zeros((GROUPS,len(x),order,FIELDS))
    code=pair(len(z),z,y,len(x),order,GROUPS,threads,out)
    if code or not np.isfinite(out).all():
        raise ArithmeticError('Chebyshev moments')
    coeff=np.ascontiguousarray((mat@out.sum(axis=0)).reshape(-1,FIELDS))
    vals=np.zeros((GROUPS,count,FIELDS))
    code=project(x.size,x,coeff,count,GROUPS,threads,vals)
    if code or not np.isfinite(vals).all():
        raise ArithmeticError('Legendre recurrence')
    p=vals.sum(axis=0)+diag
    rel=err*(abs(y).sum(axis=0)**2-diag)/diag
    if np.any(p/diag < -1.e-8):
        raise ArithmeticError('negative spectral variance')
    return p,rel,diag,len(x)


def measurements(data,area):
    loc1,y=t.observed(data,area,0)
    loc2,v=t.observed(data,area,1)
    np.testing.assert_array_equal(loc1,loc2)
    return loc1,np.column_stack([y,v])


def validate(area,loc,y,p,diag):
    # The small-degree comparison uses harmonic synthesis, without angular bins.
    archive=f.pd.read_csv(a.ROOT/'results'/'act_filter_stack_window.csv')
    archive=archive[archive.area==area]
    ref=np.column_stack([archive[archive.layer==layer].sort_values('ell')[['A','V']].values
                         for layer in a.MAPS[:2]])
    old=np.max(abs(ref-p[:len(ref)])/diag,axis=0)
    err=np.max(abs(p[0]-y.sum(axis=0)**2)/diag)
    # This check changes both order and scale without any rotation of the sites.
    alt,eps,d,cells=transform(loc,y,len(p),order=24,step=5.5,threads=4)
    other=np.max(abs(alt-p)/diag,axis=0)
    if max(err,old.max(),other.max())>2.e-8:
        raise ArithmeticError(('comparison',err,old,other))
    return old,other,eps


def run():
    data=a.collect()
    rows=[]
    checks=[]
    for area in f.AREAS:
        loc,y=measurements(data,area)
        print(area,'ordered pairs',len(loc)*(len(loc)-1),flush=True)
        p,eps,d,n=transform(loc,y,COUNT)
        print(area,'degree range',len(p),n,'cells',flush=True)
        old,diff,allow=validate(area,loc,y,p,d)
        for j,layer in enumerate(a.MAPS[:2]):
            for i,role in enumerate(['aperture','constrained']):
                l=2*j+i
                rec=dict(area=area,layer=layer,role=role,diag=d[l],cells=n,
                   nodes=n*20,limit=COUNT-1,allow=eps[l],alternate_allow=allow[l],
                   harmonic=old[l],alternate=diff[l])
                checks.append(rec)
                print(rec,flush=True)
        # Retain fine powers rather than a dense table of harmonic modes or pair angles.
        rows.append(f.pd.DataFrame(dict(area=area,ell=np.arange(COUNT),
                 yA=p[:,0],yV=p[:,1],TA=p[:,2],TV=p[:,3])))
    a.write('tail_check',checks)
    a.write('tail_degrees',f.pd.concat(rows,ignore_index=True))


if __name__=='__main__':
    run()
