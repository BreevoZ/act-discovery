"""Z107. Cross-fit a transported local shape template from disjoint groups of sources."""
from dataclasses import dataclass
import numpy as np
from scipy.sparse import csr_matrix
from . import racs_tile_axes as t

d=t.d
SEED=262077
TERMS=['raw','split','shared','pooled','shared_minus_split','removed','upper_margin',
       'lower_margin','raw_cross','split_cross']


def folds(w,seed=SEED):
    if not w.id.is_unique:
        raise ValueError('source ID')
    order=np.argsort(w.id.values)
    code=np.empty(len(w),dtype=int)
    code[order]=np.random.default_rng(seed).integers(4,size=len(w))
    return code


@dataclass
class Kernel:
    count: csr_matrix
    norm: csr_matrix
    numerator: csr_matrix

    def reference(self,code,values,keep):
        if len(code)!=len(keep) or values.shape!=code.shape or not np.isfinite(values).all():
            raise ValueError('shape template')
        assignment=np.eye(4)[code]*keep[:,None]
        n=self.count@assignment
        den=self.norm@assignment
        num=self.numerator@(assignment*values[:,None])
        out=np.divide(num,den,out=np.zeros_like(num),where=den>0.)
        use=(n>=2)&(code[:,None]!=np.arange(4))
        return out,use,n


def kernel(w,sigma=1.):
    """Gaussian in true angular radius. Row is target. Complex phase transports to it."""
    if not sigma>0.:
        raise ValueError('width')
    p=d.pairs(w,0.,3.*sigma).directed()
    k=np.exp(-.5*(p.sep/sigma)**2)
    def csr(v):
        return csr_matrix((v,(p.i,p.j)),shape=(len(w),len(w)))
    return Kernel(csr(np.ones(len(k))),csr(k),csr(k*p.frame()))


@dataclass
class Geometry:
    i: np.ndarray
    j: np.ndarray
    phase: np.ndarray
    sep: np.ndarray

    @classmethod
    def from_pairs(cls,p):
        return cls(p.i,p.j,p.frame(),p.sep)


def evaluate(p,keep,y,centers,supported,record=False):
    # A reference fold must support both endpoints for symmetric assignments.
    allowed=supported[p.i]&supported[p.j]
    count=allowed.sum(axis=1)
    ok=keep[p.i]&keep[p.j]&(count>=2)
    if not ok.any():
        raise ArithmeticError('insufficient reference positions')
    i,j=p.i[ok],p.j[ok]
    use=allowed[ok]
    n=count[ok]
    phase=p.phase[ok]
    x=(y[i,None]-centers[i])*use
    z=(y[j,None]-centers[j])*use
    raw=y[i].conj()*y[j]*phase
    total=x.sum(axis=1).conj()*z.sum(axis=1)*phase
    diag=np.einsum('ij,ij->i',x.conj(),z)*phase
    shared=diag/n
    split=(total-diag)/(n*(n-1.))
    pooled=total/n**2
    if record:
        np.testing.assert_allclose(pooled,split+(shared-split)/n,atol=1.e-12)
    y0,ss,sh=raw.real,split.real,shared.real
    scores=np.column_stack([y0,ss,sh,pooled.real,sh-ss,y0-ss,y0*.25-ss,y0*.25+ss,
                            raw.imag,split.imag])
    if not np.isfinite(scores).all():
        raise ArithmeticError('invalid correlation')
    if record:
        return ok,n,scores
    return len(scores),scores.mean(axis=0)


def fit(w,p,h,y,code,keep=None,record=False):
    if keep is None:
        keep=np.ones(len(w),bool)
    mean,allow,n=h.reference(code,y,keep)
    if record:
        return mean,allow,n,evaluate(p,keep,y,mean,allow,True)
    return evaluate(p,keep,y,mean,allow)


def predict(w,code,y,centers,use,n,meta):
    """Average all available out-of-group templates, excluding the object being predicted."""
    groups=use.sum(axis=1)
    ok=groups>=2
    avg=np.divide((centers*use).sum(axis=1),groups,out=np.zeros(len(y),complex),where=groups>0)
    if np.any(use[np.arange(len(y)),code]):
        raise ValueError('self reference')
    def row(k):
        mask=ok if k<0 else ok&(code==k)
        loss=np.mean(abs(y[mask]-avg[mask])**2)
        base=np.mean(abs(y[mask])**2)
        q=(y[mask]*avg[mask].conj()).real
        return dict(**meta,fold=k,objects=mask.sum(),neighbors=n[mask][use[mask]].mean(),
                zero=base,loss=loss,skill=1.-loss/base,dot=q.mean(),
                align=(q/np.maximum(1.e-12,abs(avg[mask])*abs(y[mask]))).mean(),
                mean_amplitude=np.mean(abs(avg[mask])))
    return [row(k) for k in [-1,0,1,2,3]],avg,ok


def point(w,p,h,y,code,meta,out):
    centers,valid,counts,(keep,k,scores)=fit(w,p,h,y,code,record=True)
    pstats,mean,ok=predict(w,code,y,centers,valid,counts,meta)
    out['prediction'].extend(pstats)
    use=p.sep[keep]
    if meta['case']=='main':
        columns=['id','ra','dec','tile','flux','ratio','elong','pa']
        rows=w[columns].copy()
        rows=rows.assign(fold=code,valid=ok,spin_real=mean.real,spin_imag=mean.imag,
                         amplitude=abs(mean),alignment=(mean.conj()*y).real)
        d.write('split_positions',rows)
    support=len(np.unique(np.r_[p.i[keep],p.j[keep]]))
    q=scores.mean(axis=0)
    out['points'].append(dict(**meta,n=len(w),represented=support,total=len(keep),
              pairs=keep.sum(),three=(k==3).sum(),**dict(zip(TERMS,q,strict=True))))
    for lo,hi in [(.2,.4),(.4,.6),(.6,.8),(.8,1.),(1.,1.2)]:
        select=(use>=lo)&(use<hi)
        if select.any():
            out['scale'].append(dict(**meta,lo=lo,hi=hi,pairs=select.sum(),
                           **dict(zip(TERMS,scores[select].mean(axis=0),strict=True))))
    return q


def trials():
    z=d.population()
    catalog=d.select(z,'main')
    p=Geometry.from_pairs(d.pairs(catalog))
    code=folds(catalog)
    unit=np.exp(2.j*np.deg2rad(catalog.pa.values))
    h=kernel(catalog)
    yield catalog,p,h,unit,code,'main',1.,SEED
    yield catalog,p,h,unit*catalog.ell.values,code,'weighted',1.,SEED
    for i in range(1,6):
        yield catalog,p,h,unit,folds(catalog,SEED+i),'seed'+str(i),1.,SEED+i
    del h
    for sigma in [.5,.75,1.5,2.]:
        yield catalog,p,kernel(catalog,sigma),unit,code,'scale'+str(sigma),sigma,SEED
    for tag in ['eight','moderate','bright','strong','wide','long']:
        s=d.select(z,tag)
        y=np.exp(2.j*np.deg2rad(s.pa.values))
        yield s,Geometry.from_pairs(d.pairs(s)),kernel(s),y,folds(s),tag,1.,SEED


def run():
    out={k:[] for k in ['prediction','points','scale']}
    for w,p,h,y,code,tag,width,seed in trials():
        meta=dict(case=tag,width=width,seed=seed)
        result=point(w,p,h,y,code,meta,out)
        print(tag,len(w),out['points'][-1]['pairs'],result[:4],flush=True)
    for name,rows in out.items():
        d.write('split_'+name,rows)


if __name__=='__main__':
    run()
