"""Z28b. Actual excision of ACT disks, refined photometry and coverage changes."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.spatial import cKDTree
from . import moving_radius as s
from .compact import signature
from .pair_reference import cached
from .shell_data import stack

c,r,d,al,cell=s.c,s.r,s.d,s.al,s.cell
BASE=c.BASE/'excision'
CASES=['native','sub_fixed','sub_new','select5','mask5','select10','mask10','clear']
FIELDS=cell.FIELDS+['usable','matched','other']
CODES=[s.FIELDS.index(f) for f in FIELDS]
W=np.stack(list(al.FILTERS.values()))
FLOOR=.8


def outside(band):
    """Keep all geometric area in the denominator of the coverage threshold."""
    a=band.copy()
    a[...,1]-=band[...,2]
    a[...,3:8]-=band[...,8:]
    a[...,2]=0.
    a[...,8:]=0.
    if (a[...,1]<-1.e-14).any() or (a[...,1]>band[...,1]+1.e-14).any():
        raise ArithmeticError('areas under excision')
    return a


def remeasure(patch,h,xy,radius):
    lo,left=patch.origin
    ny,nx=patch.flag.shape
    mask=cell.disks(h,xy,lo,lo+ny,left,left+nx,radius=radius)
    flag=np.where(patch.flag>0,1+mask.astype(np.uint8),np.uint8(0))
    if ((patch.flag==2)&(flag!=2)).any():
        raise ValueError('nested disks')
    return replace(patch,flag=flag)


def empty(key):
    n=len(CASES)
    return dict(block=key,n=np.zeros(n,int),support=np.zeros(n,int),power=np.zeros((n,3)),
          summed=np.zeros((n,len(FIELDS),3)),matrix=np.zeros((n,len(W),len(FIELDS),3,3)),
          changed=np.zeros(2,int),exposure=np.zeros(2),audit=np.zeros(4))


def filters(data):
    """Fields last to map and two named radial filters first."""
    return np.einsum('nkbf,hb->nhfk',data,W)


def fit(result,tab,t,x,cat,take,choices):
    n=int(take.sum())
    for label,band in choices.items():
        result['support'][CASES.index(label)]=n
    if n<c.MIN:
        return
    net,rank=r.residuals(tab.iloc[take],t[take],x[take],'joint')
    for label,band in choices.items():
        k=CASES.index(label)
        a=band[take]
        if (a[...,1]<=0.).any():
            raise ArithmeticError('empty band on common support')
        y=np.concatenate([a[...,3:8]/a[...,1:2],a[...,1:2]/a[...,0:1],cat[take]],axis=-1)
        z=filters(y)
        result['n'][k]=n
        result['power'][k]=(net**2).sum(axis=0)
        result['summed'][k,:,:]=y.sum(axis=(0,2)).T
        ans=(net.T@z.reshape(n,-1)).reshape(3,len(W),len(FIELDS),3)
        result['matrix'][k]=np.moveaxis(ans,0,2)


def nonoverlap(tab,tree):
    p=c.points(tab.ra.values,tab.dec.values)
    dr=cell.maximum(tab.chi.values)+5.*c.ARCMIN
    return tree.query(p,workers=1)[0]>2.*np.sin(dr*.5)


def area(inputs,xy,cat,tree,tab,t,x,order,raw,block,check):
    ans=empty(block)
    idx=order.get(block,[])
    if len(idx)!=raw[block][2]:
        raise ArithmeticError('center count')
    if len(idx)<c.MIN:
        return ans
    a=tab.iloc[idx]
    patch=cell.prepare(inputs,a.ra.values,a.dec.values,a.chi.values,xy)
    main=cell.rings(patch.measure())
    sub=patch.measure(4)
    fine=cell.rings(sub)
    enlarged=remeasure(patch,inputs[0],xy,10.)
    alt=cell.rings(enlarged.measure())
    np.testing.assert_allclose(alt[...,:2],main[...,:2],atol=1.e-16)
    np.testing.assert_allclose(alt[...,3:8],main[...,3:8],atol=1.e-16)
    if check:
        j=int(np.argmax(patch.chi))
        brute=patch.brute(j,4)
        np.testing.assert_allclose(sub[j],brute,rtol=5.e-9,atol=5.e-14)
        answer=enlarged.brute(j)
        np.testing.assert_allclose(alt[j],cell.rings(answer[None])[0],rtol=5.e-9,atol=5.e-14)
        ans['audit'][:]=[1.,abs(sub[j]-brute).max(),
                   abs(alt[j]-cell.rings(answer[None])[0]).max(),patch.chi[j]]
    c5,c10=outside(main),outside(alt)
    ordinary=s.fraction(main)>=FLOOR
    finer=s.fraction(fine)>=FLOOR
    short=s.fraction(c5)>=FLOOR
    long=s.fraction(c10)>=FLOOR
    clear=ordinary&nonoverlap(a,tree)
    if (np.any(short&~ordinary) or np.any(long&~short) or np.any(clear&~short)
           or (abs(main[clear,...,2])>1.e-14).any()):
        raise ArithmeticError('coverage nesting')
    ans['changed'][:]=[(ordinary&~finer).sum(),(~ordinary&finer).sum()]
    ans['exposure'][:]=[main[ordinary,...,1].sum(),main[ordinary,...,0].sum()]
    labels=r.catalog(a,tree,cat.z)
    for take,choices in [(ordinary,dict(native=main,sub_fixed=fine)),(finer,dict(sub_new=fine)),
                         (short,dict(select5=main,mask5=c5)),(long,dict(select10=main,mask10=c10)),
                         (clear,dict(clear=main))]:
        fit(ans,a,t[idx],x[idx],labels,take,choices)
    return ans


def from_parent(parent,j=0):
    """Identical format for the four original control models."""
    mat=np.take(parent['response'][:,j],CODES,axis=-1)
    raw=np.einsum('gikbf,hb->ghfik',mat,W)
    total=np.take(parent['total'][:,j],CODES,axis=-1).sum(axis=2).transpose(0,2,1)
    return dict(power=np.diagonal(parent['gram'][:,j],axis1=1,axis2=2),
                n=parent['n'][:,j],matrix=raw,summed=total,support=parent['support'][:,j])


def validate(data,parent):
    np.testing.assert_array_equal(data['block'],parent['block'])
    if not all(np.isfinite(x).all() for x in data.values()):
        raise ArithmeticError('nonfinite area records')
    ref=from_parent(parent)
    for name in ref:
        np.testing.assert_allclose(ref[name],data[name][:,0],rtol=5.e-9,atol=2.e-7)
    for i,j in [(0,1),(3,4),(5,6)]:
        for key in ['n','power']:
            np.testing.assert_array_equal(data[key][:,i],data[key][:,j])
        np.testing.assert_array_equal(data['matrix'][:,i,:,-2:],data['matrix'][:,j,:,-2:])
    if (data['n'].sum(axis=0)==0).any():
        raise ValueError('no measurements')


def collect(tag,verified=False,read_only=False):
    start=monotonic()
    parent=s.collect(tag,read_only=True)
    _,_,tab,t,block=d.populations(tag)
    cat=d.cp.Catalogs.read()
    stamp=signature(s.version(tag,tab,t,block,cat),Path(__file__),CASES,FIELDS,W,FLOOR)
    paths=[BASE/tag/f'{i:04d}.npz' for i in range(0,len(block),s.BATCH)]
    if any(not p.exists() for p in paths):
        if read_only:
            raise ValueError('run moving_mask first')
        if not verified:
            s.verify()
        cell.native()
    prepared=None
    parts=[]
    with s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=3) as pool:
        for i,path in enumerate(paths):
            blocks=block[i*s.BATCH:(i+1)*s.BATCH]
            def build():
                nonlocal prepared
                if prepared is None:
                    txt,stat,x,grid,raw=r.prepare(tag,inputs[0],tab,t)
                    del grid
                    order=txt.groupby('block').indices
                    xy=cell.cluster_xy(inputs[0],cat.xy)
                    prepared=xy,cat,cKDTree(cat.xy),txt,stat,x,order,raw
                def job(k):
                    return area(inputs,*prepared,k,k==blocks[0])
                out=stack(list(pool.map(job,blocks)))
                q=i*s.BATCH
                validate_piece=from_parent({k:v[q:q+len(blocks)] for k,v in parent.items()})
                for name in validate_piece:
                    np.testing.assert_allclose(out[name][:,0],validate_piece[name],
                                               rtol=5.e-9,atol=2.e-7)
                print(tag,q+len(blocks),len(block),round(monotonic()-start,1),flush=True)
                return out
            parts.append(cached(path,signature(stamp,blocks),build))
    data={k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
    validate(data,parent)
    return data,parent


if __name__=='__main__':
    s.verify()
    for tag in r.cx.TAGS:
        val,_=collect(tag,verified=True)
        print(tag,val['n'].sum(axis=0),val['changed'].sum(axis=0),val['audit'].max(axis=0))
