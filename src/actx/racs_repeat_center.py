"""Z110. Cross-epoch products centered using disjoint references at each radio source."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from . import racs_repeat_sample as a,racs_axis_split as s
from .compact import ROOT,write_csv

NAMES=['same','local','reference','shared','pooled','turn','turn_local','weighted',
       'observed','amp1','amp2','beam1','beam2','width1','width2','width_mid','abs_change',
       'signed_change','spectral','log_flux','offset_low','offset_mid','psf_shape','noise2',
       'ref1','ref2','p_major','trace','snr2']


def write(key,rows):
    write_csv(ROOT/'results'/('racs_repeat_act_'+key+'.csv'),pd.DataFrame(rows))


def score(x,y,totals):
    """Return eligible rows, three complex moments and the two local spin predictions."""
    count,norm,sx,sy=totals
    ok=count>=2
    n=ok.sum(axis=1)
    g=n>=2
    if not np.all(norm[ok]>0):
        raise ArithmeticError('positive weights required')
    m=np.divide(sx,norm,out=np.zeros_like(sx),where=ok)
    h=np.divide(sy,norm,out=np.zeros_like(sy),where=ok)
    first=(x[:,None]-m)*ok
    second=(y[:,None]-h)*ok
    cross=first.sum(axis=1).conj()*second.sum(axis=1)
    equal=np.einsum('ij,ij->i',first.conj(),second)
    k=np.maximum(2,n)
    split=(cross-equal)/(k*(k-1.))
    shared=equal/k
    pooled=cross/k**2
    return g,n,split,shared,pooled,m.sum(axis=1)/k,h.sum(axis=1)/k


@dataclass
class Neighborhood:
    code: np.ndarray
    ref: np.ndarray
    cell: np.ndarray
    weight: np.ndarray
    first: np.ndarray
    second: np.ndarray

    @classmethod
    def fit(cls,w,x,y,sigma=1.,seed=s.SEED):
        code=s.folds(w.assign(id=w.r1),seed)
        p=s.d.pairs(w,0.,3.*sigma).directed()
        keep=code[p.i]!=code[p.j]
        k=p.subset(keep)
        weight=np.exp(-.5*(k.sep/sigma)**2)
        factor=weight*k.frame()
        return cls(code,k.j,4*k.i+code[k.j],weight,factor*x[k.j],factor*y[k.j])

    def accumulate(self,idx=slice(None)):
        cell=self.cell[idx]
        def total(q=None):
            return np.bincount(cell,None if q is None else q[idx],
                               minlength=len(self.code)*4).reshape(-1,4)
        def spin(q):
            return total(q.real)+1.j*total(q.imag)
        return total(),total(self.weight),spin(self.first),spin(self.second)

    def removals(self,region,full):
        """Subtract exactly those edge contributions whose reference belongs to the deleted block."""
        ids,code=np.unique(region,return_inverse=True)
        edge=code[self.ref]
        order=np.argsort(edge,kind='stable')
        offsets=np.r_[0,np.cumsum(np.bincount(edge,minlength=len(ids)))]
        for j,key in enumerate(ids):
            removed=self.accumulate(order[offsets[j]:offsets[j+1]])
            yield key,code!=j,tuple(u-v for u,v in zip(full,removed,strict=True))


def inputs(w):
    return a.unit(w.e1.values),a.unit(w.e2.values)


def values(w,x,y,fit):
    ok,n,local,shared,pooled,m,h=fit
    z=x.conj()*y
    if not np.isfinite(z).all():
        raise ValueError('spin values')
    np.testing.assert_allclose(pooled[ok],(local+(shared-local)/np.maximum(n,1))[ok],atol=1.e-12)
    data=[z.real,local.real,(z-local).real,shared.real,pooled.real,z.imag,local.imag,w['product'],
       (x.conj()*a.unit(w.raw2.values)).real,w.amp1,w.amp2,w.mark1,w.mark2,w.wide,w.p_wide,w.mid_wide,
       abs(w.D),w.D,w.Am,np.log(w.F),w.sep,w.mid_sep,np.log(w.p_beam1/w.p_beam2),w.p_noise,
       (x.conj()*m).real,(y.conj()*h).real,w.p_axis,w.trace2,np.log(w.p_flux/w.p_wide/w.p_noise)]
    arr=np.column_stack(data)
    if arr.shape!=(len(w),len(NAMES)) or not np.isfinite(arr).all():
        raise ValueError('diagnostic matrix')
    return arr


def prepare(w,sigma=1.,seed=s.SEED):
    x,y=inputs(w)
    model=Neighborhood.fit(w,x,y,sigma,seed)
    full=model.accumulate()
    fit=score(x,y,full)
    arr=values(w,x,y,fit)
    return model,full,fit,arr


def run():
    w=a.collect()
    model,full,fit,arr=prepare(w)
    x,y=inputs(w)
    ok,n,local,shared,pooled,m,h=fit
    if (full[0][np.arange(len(w)),model.code]!=0).any():
        raise ArithmeticError('self reference')
    # Compare the complete reference construction to the earlier sparse implementation.
    ref=s.kernel(w)
    z1,u,_=ref.reference(model.code,x,np.ones(len(w),bool))
    z2,v,_=ref.reference(model.code,y,np.ones(len(w),bool))
    np.testing.assert_array_equal(u,v)
    np.testing.assert_array_equal(u.sum(axis=1),n)
    direct=np.zeros(len(w),complex)
    for j in range(4):
        for k in range(4):
            if j==k:
                continue
            direct+=u[:,j]*v[:,k]*(x-z1[:,j]).conj()*(y-z2[:,k])
    np.testing.assert_allclose(direct[ok],local[ok]*n[ok]*(n[ok]-1),atol=1.e-11,rtol=0.)
    diag=[]
    for meta,g in a.strata(w):
        good=g&ok
        r=arr[good]
        diag.append(dict(**meta,total=g.sum(),retained=good.sum(),three=(good&(n==3)).sum(),
                 neighbors=np.median(full[0][good].sum(axis=1)),mean1=abs(m[good]).mean(),
                 mean2=abs(h[good]).mean(),**dict(zip(NAMES,r.mean(axis=0),strict=True))))
    write('reference',diag)
    print('disjoint reference edges',len(model.ref),'supported',ok.sum())
    t=pd.DataFrame(diag)
    print(t[t.structure=='both'][['flag','band','total','retained','three','neighbors','same',
                                   'local','shared','pooled','turn','turn_local']].round(5).to_string(index=False))


if __name__=='__main__':
    run()
