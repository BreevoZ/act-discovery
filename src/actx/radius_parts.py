"""Z29. Linear allocation of the Z28 matrices among nested optical layers."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.spatial import cKDTree
from . import moving_radius as s,radius_layers as l
from .compact import signature
from .pair_reference import cached
from .shell_data import stack

c,cell,al,d,r=s.c,s.cell,s.al,s.d,s.r
BASE=c.BASE/'layers'
MODELS=['raw','joint','marginal','shared']
FIELDS=cell.FIELDS+['usable','spectra','matched','other']
CODES=[s.FIELDS.index(k) for k in FIELDS]
W=np.stack(list(al.FILTERS.values()))


def adjusted(tab,t,x,part):
    """Apply exactly the same adjustment to each contribution to a given score."""
    n=len(tab)
    bases=[]
    answers={'raw':part}
    ranks=np.zeros((4,3),int)
    for key in ['joint','marginal']:
        answers[key]=np.zeros_like(part)
    for j in range(3):
        z=r.basis(tab,t[:,j],x[:,j],True)
        bases.append(z)
        for key,q in [('joint',z),('marginal',z[:,:-2])]:
            y,rank=r.remove(q,part[:,j])
            answers[key][:,j]=y
            ranks[MODELS.index(key),j]=rank
    y,rank=r.remove(np.column_stack(bases),part.reshape(n,-1))
    answers['shared']=y.reshape(n,3,len(l.TERMS))
    ranks[3]=rank
    net=np.stack([answers[k] for k in MODELS],axis=1)
    # The raw first moment can be nonzero on the data.
    np.testing.assert_allclose(net[:,1:].sum(axis=0),0.,atol=2.e-7)
    np.testing.assert_allclose(np.einsum('ngip,ni->gip',net[:,1:],t[:,:,0]),0.,atol=1.e-6)
    np.testing.assert_allclose(np.einsum('nip,nj->ipj',net[:,3],t[:,:,0]),0.,atol=1.e-6)
    if (net[:,:,0,0]!=0.).any() or (net[:,:,:,1:][:,:,~l.HIGH]!=0.).any():
        raise ArithmeticError('support of layer components')
    return net,ranks


def blank(block):
    return dict(block=block,n=0,rank=np.zeros((4,3),int),
        count=np.zeros((3,4)),predicted=np.zeros((3,3)),sums=np.zeros((3,4)),
        gram=np.zeros((4,3,4,4)),response=np.zeros((4,4,2,len(FIELDS),3,3)),
        audit=np.zeros(4))


def summaries(tab,t,x,observed,block):
    n=len(tab)
    ans=blank(block)
    length=l.widths(tab.chi.values)
    part,pred,count,total,ss=l.allocate(t,length,x[:,:,0])
    net,rank=adjusted(tab,t,x,part)
    ans.update(n=n,rank=rank,predicted=pred.sum(axis=0),sums=part.sum(axis=0),
         count=np.column_stack([count.sum(axis=0),(count==0).sum(axis=0),
               (count==1).sum(axis=0),(count>=2).sum(axis=0)]))
    ans['gram']=np.einsum('ngip,ngiq->gipq',net,net)
    sky=np.einsum('nkbf,hb->nhfk',observed,W)
    cross=net.reshape(n,-1).T@sky.reshape(n,-1)
    ans['response']=cross.reshape(4,3,4,2,len(FIELDS),3).transpose(0,2,3,4,1,5)
    return ans,np.stack([count,total,ss],axis=-1)


def area(inputs,xy,tree,z,grid,tab,t,x,order,block,original,audit):
    if original==0:
        return blank(block)
    order=order[block]
    a=tab.iloc[order]
    patch=cell.prepare(inputs,a.ra.values,a.dec.values,a.chi.values,xy)
    band=cell.rings(patch.measure())
    take=s.fraction(band)>=.8
    if take.sum()!=original:
        raise ArithmeticError('sample changed')
    q=order[take]
    a=tab.iloc[q]
    spectra=r.optical(a,t[q],grid)
    cat=r.catalog(a,tree,z)
    observed=s.fields(band[take],spectra,cat)[...,CODES]
    ans,data=summaries(a,t[q],x[q],observed,block)
    if audit:
        ids=np.unique([0,int(np.argmax(data[:,2,0])),int(np.argmin(data[:,1,0]))])
        ref=np.stack([l.brute(a.iloc[[i]],grid.points) for i in ids])
        np.testing.assert_allclose(data[ids],ref,atol=2.e-9,rtol=1.e-10)
        ans['audit'][:]=np.r_[len(ids),abs(data[ids]-ref).max(axis=(0,1))]
    return ans


def check(z,parent):
    np.testing.assert_array_equal(z['n'],parent['n'][:,0])
    np.testing.assert_array_equal(z['block'],parent['block'])
    if not all(np.isfinite(x).all() for x in z.values()):
        raise ArithmeticError('nonfinite decomposition')
    count=np.cumsum(z['count'][:,:,0],axis=1)
    np.testing.assert_array_equal(count,parent['count'][:,0])
    for key in ['joint','shared']:
        a,b=MODELS.index(key),r.MODELS.index(key)
        v=z['gram'][:,a].sum(axis=(2,3))
        baseline=np.diagonal(parent['gram'][:,b],axis1=1,axis2=2)
        np.testing.assert_allclose(v,baseline,atol=2.e-7,rtol=1.e-9)
        bands=np.take(parent['response'][:,b],CODES,axis=-1)
        ref=np.einsum('gikbf,hb->ghfik',bands,W)
        np.testing.assert_allclose(z['response'][:,a].sum(axis=1),ref,atol=1.e-6,rtol=1.e-8)


def collect(tag,verified=False,read_only=False):
    start=monotonic()
    parent=s.collect(tag,read_only=True)
    _,_,tab,t,block=d.populations(tag)
    cat=d.cp.Catalogs.read()
    stamp=signature(s.version(tag,tab,t,block,cat),Path(__file__),Path(l.__file__),
                    MODELS,FIELDS,W)
    paths=[BASE/tag/f'{i:04d}.npz' for i in range(0,len(block),s.BATCH)]
    if any(not p.exists() for p in paths):
        if read_only:
            raise ValueError('missing layer summaries')
        if not verified:
            s.verify()
        cell.native()
        r.b.native()
    prepared=None
    parts=[]
    with s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=3) as pool:
        for i,path in enumerate(paths):
            u=slice(i*s.BATCH,(i+1)*s.BATCH)
            blocks=block[u]
            old={k:v[u] for k,v in parent.items()}
            def build():
                nonlocal prepared
                if prepared is None:
                    a,v,x,grid,raw=r.prepare(tag,inputs[0],tab,t)
                    order=a.groupby('block').indices
                    xy=cell.cluster_xy(inputs[0],cat.xy)
                    prepared=xy,cKDTree(cat.xy),cat.z,grid,a,v,x,order
                which=old['n'][:,0].argmax()
                def job(j):
                    return area(inputs,*prepared,blocks[j],old['n'][j,0],j==which)
                out=stack(list(pool.map(job,range(len(blocks)))))
                check(out,old)
                print(tag,i*s.BATCH+len(blocks),len(block),round(monotonic()-start,1),flush=True)
                return out
            parts.append(cached(path,signature(stamp,blocks),build))
    z={k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
    check(z,parent)
    return z


if __name__=='__main__':
    s.verify()
    for tag in r.cx.TAGS:
        z=collect(tag,verified=True)
        print(tag,z['n'].sum(),z['audit'][:,0].sum(),z['audit'][:,1:].max(axis=0))
