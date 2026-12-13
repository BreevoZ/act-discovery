"""Z12. Exact, local projected- and companion-count adjustment for the wing exchange."""
from pathlib import Path
from time import monotonic
from dataclasses import dataclass
import numpy as np
from scipy.linalg import qr
from . import companion_width as w, coherence_stats as cs,cluster_partition as cp
from .compact import signature,write_npz

cm=cs.cm
EXTRA=['clip','cib_delta','triple_delta']
OUTPUTS=w.CHANNELS+EXTRA
VARIANTS=['main','far','wide','one','many','strict','outside','cell']
SEED=94615


@dataclass
class Fit:
    blocks: np.ndarray
    n: np.ndarray
    variance: np.ndarray
    order: list
    data: dict

    def select(self,field,controls=True):
        p=len(self.order)
        fields=list(range(p)) if controls else []
        use=fields+[p,p+1+OUTPUTS.index(field)]
        return cs.View(self.blocks,self.n,self.variance[:,use][:,:,use])


def extended(y):
    col=lambda label:y[:,w.CHANNELS.index(label)]
    a=col(w.PRIMARY)
    return np.c_[y,np.clip(a,-5.,5.),col('cib4_2.1')-a,col('triple_2.1')-a]


def identify(g):
    """Pivot the standardized optical Gram matrix only. Keep variation in F for the test."""
    d=np.diag(g)
    finite=np.flatnonzero(d>1.e-12)
    if not len(finite):
        return []
    s=np.sqrt(d[finite])
    a=g[finite][:,finite]/s[:,None]/s[None,:]
    _,r,j=qr(a,pivoting=True)
    rank=np.sum(np.abs(np.diag(r))>1.e-8)
    return sorted(finite[j[:rank]].tolist())


def gram(strata,wing,terms,y,keep,use_cell=False):
    j=np.flatnonzero(keep)
    keys=strata[j,:1] if use_cell else strata[j]
    order=np.lexsort(keys[:,::-1].T)
    row=j[order]
    keys=keys[order]
    edges=np.r_[0,np.flatnonzero(np.any(np.diff(keys,axis=0)!=0,axis=1))+1,len(keys)]
    freq=np.diff(edges)
    blocks=keys[edges[:-1],0]
    cell=np.r_[0,np.flatnonzero(np.diff(blocks))+1,len(blocks)]
    names=list(terms)
    matrix=np.column_stack([*[terms[k][row] for k in names],wing[row],y[row]])
    if len(cell)<5 or not np.isfinite(matrix).all() or np.any(np.diff(blocks)<0):
        raise ValueError('invalid local matrix')
    means=np.add.reduceat(matrix,edges[:-1],axis=0)/freq[:,None]
    matrix-=np.repeat(means,freq,axis=0)
    v=matrix[:,len(names)]
    vari=np.add.reduceat(v*v,edges[:-1])
    h=cell[:-1]
    n=np.diff(edges[cell])
    scatter=np.array([matrix[l:r].T@matrix[l:r] for l,r in zip(edges[h],edges[cell[1:]])])
    k=identify(scatter[:,:len(names),:len(names)].sum(axis=0))
    drop=[x for i,x in enumerate(names) if i not in k]
    idx=k+list(range(len(names),matrix.shape[1]))
    varying=vari>1.e-12
    contributing=np.add.reduceat(freq-1,h)>0
    data=dict(eligible=len(row),centers=n[contributing].sum(),groups=len(freq),active=freq[varying].sum(),varying=varying.sum(),
              multiple=freq[freq>1].sum(),nonzero=np.sum(np.abs(v)>1.e-12),
              ss=v@v,columns=len(k),dropped=' '.join(drop))
    return Fit(blocks[h][contributing],n[contributing].astype(float),scatter[contributing][:,idx][:,:,idx],[names[i] for i in k],data)


def optical(a,t,y,variant,mask):
    strata,f,terms=w.controls(a,t,far=variant=='far',wide=variant=='wide')
    k=strata[:,2:].sum(axis=1)
    keep=k>0
    if variant=='one':
        keep&=k==1
    if variant=='many':
        keep&=k>1
    if variant=='strict':
        keep&=a.strict.to_numpy()
    if variant=='outside':
        keep&=mask
    if variant not in VARIANTS:
        raise ValueError('fit')
    fit=gram(strata,f,terms,extended(y),keep,use_cell=variant=='cell')
    n=strata[keep,1]
    fit.data.update(available=len(a),mean_z=a.z.values[keep].mean(),
        angular=n.sum(),close=int(k[keep].sum()),wing=int(f[keep].sum()),
        mean_n=n.mean(),max_n=int(n.max()),mean_k=k[keep].mean(),max_k=int(k[keep].max()),
        fraction=f[keep].sum()/k[keep].sum())
    return fit


def extract(fit):
    # All radii retained for each sample. Store only parameters and their regional responses.
    view=fit.select(w.PRIMARY)
    cond=cs.condition(view.scatter.sum(axis=0))
    full=cs.estimate(view)
    base=cs.estimate(fit.select(w.PRIMARY,False))
    estimates=[cs.estimate(fit.select(k)).subset(['slope']) for k in OUTPUTS]
    primary=estimates[OUTPUTS.index(w.PRIMARY)]
    np.testing.assert_allclose(primary.score[:,0],full.score[:,0],atol=1.e-12)
    fit.data.update(condition=cond,names=' '.join(fit.order),
                    signed=cs.sign_check(view,seed=SEED),
                    null_temp=cs.sign_check(fit.select('tsznull_2.1'),seed=SEED))
    def combine(key):
        mats=[getattr(e,key) for e in estimates]
        return np.concatenate(mats+[getattr(full,key)[...,1:],getattr(base,key)[...,:1]],axis=-1)
    return dict(block=fit.blocks,n=fit.n,value=combine('value'),score=combine('score'),
                deleted=combine('deleted'),**fit.data)


def decode(arrays):
    labels=OUTPUTS+['residual_rms','one_rms','partial_r','remaining','intercept_only']
    b,n=arrays['block'],arrays['n']
    v,h,d=[arrays[k] for k in ('value','score','deleted')]
    if (v.shape!=(len(labels),) or h.shape!=(len(b),len(v)) or d.shape!=h.shape or
        not np.isfinite(h+d).all() or not np.isfinite(v).all() or (np.diff(b)<=0).any() or
        not np.all(n>0.) or n.sum()!=arrays['centers']):
        raise ValueError('invalid width checkpoint')
    np.testing.assert_allclose(h.sum(axis=0),0.,atol=1.e-8)
    return cm.Estimate(b,n>0,n>0,labels,v,h,d),n,{k:a.item() for k,a in arrays.items() if a.ndim==0}


def read(path,key):
    with np.load(path,allow_pickle=False) as z:
        arrays={k:z[k] for k in z.files if k not in ('ident','digest')}
        if str(z['ident'])!=key or str(z['digest'])!=signature(*arrays.values()):
            raise ValueError('stale compact width data')
    return decode(arrays)


def run():
    start=monotonic()
    dep=signature(Path(__file__),Path(cs.__file__),Path(cp.__file__),Path(cp.catalog.__file__),
              cp.DATA/'checksums.json',cp.raw('act'),cp.raw('xray'))
    cat=None
    result={}
    keys={key:w.key(key) for key in w.LIMITS}
    for tag in w.LIMITS:
        need=True
        for label in VARIANTS:
            path=w.BASE/f'{tag}_{label}.npz'
            key=signature(dep,keys[tag],tag,label)
            if not path.exists():
                if need:
                    if cat is None:
                        cat=cp.Catalogs.read()
                    a,r,y=w.population(tag)
                    t=w.Neighbors(r).count(a)
                    del r
                    mask=cat.masks(a,*w.LIMITS[tag])['distance']>20.
                    need=False
                fit=optical(a,t,y,label,mask)
                arrays={k:np.asarray(v) for k,v in extract(fit).items()}
                decode(arrays)
                write_npz(path,ident=key,digest=signature(*arrays.values()),**arrays)
            record=read(path,key)
            result[tag,label]=record
            print(tag,label,int(record[1].sum()),record[2]['active'],round(monotonic()-start,1),flush=True)
        if not need:
            del a,t,y
    return result


if __name__=='__main__':
    run()
