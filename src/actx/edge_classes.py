"""W3d. Exact class-conditioned permutation means for galaxy samples with different footprints."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
from astropy.io import fits
from .tracer_pair import SETS,optical,atomic,FOLDER
from .conditional_data import raw,weights
from .ucenter_data import setup,tiles
from .edge_accumulate import native,inputs,accumulate,rejected,reduce_bins
from .edge_project import BANDS,contrast,vertex_scores,Projection
from .edge_fields import CHANNELS,concat

SCALES=list(BANDS)
FILTERS=np.column_stack([contrast(*x) for x in BANDS.values()])


def decorate(c,tag):
    red,elg,lo,hi=SETS[tag]
    for t,d in zip([red,elg],c):
        parts=[]
        for cap in ['ngc','sgc']:
            with fits.open(raw(t+'_'+cap),memmap=True) as f:
                h=f[1].data
                w,_,_=weights(t,h)
                if tag=='desi':
                    kind=np.minimum(np.asarray(h['NTILE'],int),4)+10*(h['PHOTSYS']=='N')
                    simple=np.asarray(h['NTILE']>=3,int)
                elif t==red:
                    # Label 0 for non-CMASS, 1 for CMASS in footprint and 2 outside.
                    simple=1-np.asarray(h['IN_EBOSS_FOOT'],int)
                    kind=np.asarray(h['ISCMASS'],int)+simple
                    assert ((kind!=1)|(simple==0)).all()
                else:
                    kind=np.array([int(item[-2:]) for item in h['chunk']])
                    simple=np.zeros(len(h),int)
                v=np.column_stack([np.array(h[k],float) for k in ('RA','DEC','Z')])
                k=(v[:,2]>lo)&(v[:,2]<hi)&(w>0.)
                parts.append(np.column_stack([v[k],kind[k],simple[k]]))
        from .measure import sky_blocks
        a=np.vstack(parts)
        ok=np.isin(sky_blocks(a[:,0],a[:,1]),np.unique(d.region.values))
        a=a[ok]
        np.testing.assert_equal(a[:,:3],d[['ra','dec','z']].values)
        d['kind']=a[:,3].astype(int)
        d['simple']=a[:,4].astype(int)


def parts(x,kind,w):
    cls,index,n=np.unique(kind,return_inverse=True,return_counts=True)
    total=np.zeros((len(n),x.shape[1]))
    np.add.at(total,index,x)
    mu=(total/n[:,None])[index]
    residual=x-mu
    var=np.bincount(index,weights=(residual*residual)@w)/n
    scatter=np.sqrt(var/np.maximum(1,n-1))
    # For exact conditional permutation within one class the off-diagonal expectation
    # of two centered marks is minus the within-class population variance over (n-1).
    r=np.zeros((len(x),len(n)))
    r[np.arange(len(x)),index]=scatter[index]
    return mu,residual,r


def augmented(x,kind,w):
    mu,residual,r=parts(x,kind,w)
    correction=np.ones(r.shape[1])
    return np.c_[mu,r,0.*r],np.c_[residual,0.*r,r],np.r_[w,-correction,correction]


def solve(p,q,alpha):
    a,x,u=p
    b,y,v=p if q is None else q
    within=q is None
    d,h=accumulate(p,q,alpha)
    D,H=reduce_bins(d,h)
    bad=rejected(x,None if within else y)
    proj=Projection(D,bad,None if within else len(x))
    k=len(alpha)
    scores=[]
    for sl in (slice(0,k),slice(k,2*k)):
        scores.append(vertex_scores(u[:,sl],None if within else v[:,sl],alpha,bad))
    score=proj.project(H[:,:2],np.column_stack(scores))
    g=proj.inv@FILTERS
    if abs(proj.G@g-FILTERS).max()>2.e-9:
        return np.full((len(SCALES),2),np.nan)
    return g.T@score


def sweep(tile,g,key):
    P,_,X,index,target=tile.matrices(10)
    w=np.bincount(index,minlength=X[0].shape[1])/len(index)
    kind=[d[key].values for d in g]
    pairs=[]
    for i,j in CHANNELS:
        if i==j:
            a,b,alpha=augmented(X[i],kind[i],w)
            u=solve(inputs(P[i],g[i],a,b),None,alpha)
        else:
            red=inputs(P[0],g[0],*parts(X[0],kind[0],w)[:2])
            elg=inputs(P[1],g[1],*parts(X[1],kind[1],w)[:2])
            u=solve(red,elg,w)
        pairs.append(u)
    ncat=[len(np.unique(k)) for k in kind]
    power=[np.mean((parts(x,k,w)[0]**2)@w) for x,k in zip(X,kind)]
    return dict(block=tile.block,n=len(target),classes=ncat,power=power,
                counts=[np.bincount(k,minlength=32) for k in kind],values=np.stack(pairs,axis=1))


def archive(tag,key):
    return FOLDER/f'pairgraph_{tag}_{key}.npz'


def run(a,tag):
    native()
    start=monotonic()
    q,c,z0=setup(a,tag,decorate=decorate)
    local=tiles(q,c,z0)
    idx=[d.groupby('region').indices for d in c]
    for key in (['kind','simple'] if tag=='eboss' else ['kind']):
        def one(t):
            return sweep(t,[d.iloc[x[t.block]] for d,x in zip(c,idx)],key)
        values=[]
        with ThreadPoolExecutor(max_workers=5) as pool:
            for j,out in enumerate(pool.map(one,local)):
                values.append(out)
                if j%50==49:
                    print(tag,key,j+1,round(monotonic()-start,1),flush=True)
        obj=concat(values)
        atomic(archive(tag,key),scales=SCALES,**obj)
        print(tag,key,len(values),round(monotonic()-start,1),flush=True)


if __name__=='__main__':
    a=optical()
    for tag in SETS:
        run(a,tag)
