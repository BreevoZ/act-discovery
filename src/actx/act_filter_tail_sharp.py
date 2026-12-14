"""Z124b. Recover angular spectra at very high degree without an alm array."""
import ctypes as ct
from functools import lru_cache
from math import factorial
import numpy as np
from scipy.fft import fft
from . import act_filter_tail_bands as c
from .sky_basis import compile_local,F64

g,t,k,a,f=c.g,c.t,c.k,c.a,c.f
COUNTS=dict(north=65536,south=196608)
ALT=(22,5./6.)


@lru_cache(maxsize=1)
def native():
    fn=compile_local('pair_fourier').cosine_legendre
    fn.argtypes=[F64,F64,ct.c_int,ct.c_int]
    fn.restype=ct.c_int
    return fn


def convert(moments,threads=5):
    w=np.ascontiguousarray(moments,float)
    if w.ndim!=2 or w.shape[1]!=4 or not np.isfinite(w).all():
        raise ValueError('moment array')
    out=np.empty_like(w)
    if native()(w,out,len(w),threads) or not np.isfinite(out).all():
        raise ArithmeticError('cosine transform')
    return out


def relative_nodes(order):
    phi=np.pi*(np.arange(order)+.5)/order
    basis=(2./order)*np.cos(np.outer(phi,np.arange(order)))
    basis[:,0]*=.5
    return .5*(1.+np.cos(phi)),basis


def cosine(bins,count):
    cells,order,p=bins.shape
    if count>2*cells or p!=4:
        raise ValueError('FFT size')
    where,mat=relative_nodes(order)
    z=mat@bins
    out=np.zeros((count,p))
    wave=-1j*np.pi*np.arange(count)/cells
    for j,x in enumerate(where):
        value=fft(z[:,j].T,n=2*cells,axis=-1,workers=1)[:,:count]
        out+=(value*np.exp(wave*x)).real.T
    return out


def transform(loc,y,count,order=18,factor=1.,threads=5):
    cells=int(np.ceil(factor*count))
    if (not 8<=count<=210000 or not 8<=order<=24 or not .75<=factor<=1.1 or
        threads<1 or threads>g.GROUPS or y.shape!=(len(loc),4) or loc.shape!=(len(y),2)
        or not np.isfinite(loc).all() or not np.isfinite(y).all() or len(y)>30000):
        raise ValueError('bound arrays')
    x=np.ascontiguousarray(t.xyz(loc),float)
    t0=np.ascontiguousarray(y,float)
    total=np.zeros((g.GROUPS,cells,order,4))
    if g.functions()[0](len(y),x,t0,cells,order,g.GROUPS,threads,total):
        raise ArithmeticError('nonuniform inputs')
    bins=total.sum(axis=0)
    del total
    mu=cosine(bins,count)
    diag=np.sum(t0**2,axis=0)
    y2=convert(mu,threads)+diag
    err=2.*(np.pi*(count-1)/(4.*cells))**order/factorial(order)
    allow=err*(abs(y).sum(axis=0)**2-diag)/diag
    if np.any(y2<=0.) or not np.isfinite(y2).all():
        raise ArithmeticError('nonpositive power')
    return y2,diag,allow,cells


def ceiling(row,ratio):
    q0=ratio-.0005
    D=.999*(q0*k.BASE*row.A-row.V)
    T=1.001*(row['T']+(1.-q0)*k.BASE*row.TA)
    return q0,t.threshold(D,T)


def validate(count):
    """Known cosine sequences at all degrees, including the highest."""
    angles=np.array([.004,.307,1.1,2.912])
    seq=np.cos(np.arange(count)[:,None]*angles)
    value=convert(seq)
    x=np.cos(angles)
    # Independent Legendre recurrence on the angular points.
    direct=np.polynomial.legendre.legvander(x,count-1).T
    change=np.max(abs(direct-value),axis=0)
    if np.max(change)>1.e-8:
        raise ArithmeticError('pure mode')
    return [dict(angle=v,error=d,limit=count-1) for v,d in zip(angles,change,strict=True)]


def analyze(area,loc,y):
    count=COUNTS[area]
    budget=f.pd.read_csv(a.ROOT/'results'/'act_filter_tail_budget.csv')
    original=f.pd.read_csv(a.ROOT/'results'/'act_filter_tail_main.csv')
    val,diag,eps,cells=transform(loc,y,count)
    print(area,'primary degrees',count,'cells',cells,flush=True)
    alt,_,extra,other=transform(loc,y,count,*ALT,threads=4)
    print(area,'validation cells',other,flush=True)
    change=np.max(abs(val-alt)/diag,axis=0)
    small=np.column_stack([c.powers(area,sym) for sym in ['y','T']])
    recurrence=np.max(abs(small-val[:g.COUNT])/diag,axis=0)
    if max(change.max(),recurrence.max(),eps.max(),extra.max())>2.e-8:
        raise ArithmeticError('independent spectra')
    rows=[]
    trace=[]
    for j,layer in enumerate(a.MAPS[:2]):
        which=slice(2*j,2*j+2)
        p=val[:,which]
        d=diag[which]
        target=original[(original.area==area)&(original.layer==layer)].iloc[0]
        row=budget[(budget.area==area)&(budget.layer==layer)].iloc[0]
        np.testing.assert_allclose(d,[row.A,row.V],rtol=1.e-10)
        q0,needed=ceiling(row,target.ratio)
        base=c.maximum(p,t.LOW)
        def perturb(sign):
            trial=p+sign*1.e-7*d*[-1.,1.]
            return c.maximum(trial,t.LOW)['ratio']
        lower,upper=perturb(-1.),perturb(1.)
        if lower<=q0 or needed>count:
            raise ArithmeticError(('open upper edge',lower,q0,needed,count))
        ell=k.ratio(p[t.LOW:])
        result=dict(area=area,layer=layer,count=count,cells=cells,altcells=other,
            required=needed,tail=q0,lower=lower,upper=upper,
            **base,diagonal=row.V/(k.BASE*row.A),maxdegree=ell.max(),degree=t.LOW+ell.argmax(),
            high=k.ratio(p[g.COUNT:]).max(),fail=int((ell>=1.).sum()),allow=eps[which].max(),
            alt_allow=extra[which].max(),alternate=change[which].max(),
            recurrence=recurrence[which].max())
        print(result,flush=True)
        rows.append(result)
        for l in range(0,count,1024):
            block=p[l:l+1024]
            r=k.ratio(block)
            m=np.arange(l,l+len(block))
            avg=(2*m+1.)@block
            trace.append(dict(area=area,layer=layer,first=l,last=m[-1],
                A=avg[0],V=avg[1],ratio=k.ratio(avg),max_degree=m[np.argmax(r)],
                peak=r.max(),minimum=r.min()))
    return rows,trace


def run():
    data=a.collect()
    rows=[]
    trace=[]
    for area in f.AREAS:
        one,two=analyze(area,*g.measurements(data,area))
        rows+=one
        trace+=two
    checks=validate(max(COUNTS.values()))
    a.write('tail_sharp',rows)
    a.write('tail_trace',trace)
    a.write('tail_modes',checks)


if __name__=='__main__':
    run()
