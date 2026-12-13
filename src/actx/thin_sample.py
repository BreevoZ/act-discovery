"""Center-only sufficient statistics and conditional draws for the Z10 path."""
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from . import thin_reference as tr,cmass_sky as cs,cmass_project as cp
from .compact import signature,write_npz

cg=cp.cg
rl=cg.rl
FOLDER=rl.vd.FOLDER/'compact'/'thinning'
OUT=cg.OUT
CHANNELS={'act':['mv_low','pol_low','curl_low','diff_low'],'external':['MV_low','PP_low','MV_mf']}


def observed(a,foot,sky):
    q,w,loc=rl.sightlines(a,foot,sky)
    valid=w[:,0]>0
    q=q.loc[valid]
    centers=np.ascontiguousarray(loc.reshape(len(w),-1,2)[valid,0])
    y=[]
    for label in CHANNELS[foot]:
        if foot=='act':
            key,band=label.split('_')
            y.append(rl.maps.field(sky[foot],key,band,centers))
        else:
            alm,n=sky[foot][label]
            y.append(rl.pr.synth(alm,centers,n,epsilon=1.e-8))
    return q,np.column_stack(y)


def group_center(x,ptr):
    n=np.diff(ptr)
    u=np.add.reduceat(x,ptr[:-1],axis=0)/n.reshape((-1,)+(1,)*(x.ndim-1))
    return x-np.repeat(u,n,axis=0)


def moments(a,y,reference):
    w,_,_,h=rl.lr.strata(a)
    ix=np.lexsort((h,a.block))
    block=a.block.values[ix]
    g=h[ix]
    first=np.r_[0,1+np.flatnonzero(np.diff(g)),len(g)]
    if len(np.unique(g))!=len(first)-1:
        raise ValueError('stratum crosses regions')
    counts,d,naive=reference.accumulate(a.iloc[ix],first)
    rows=np.r_[0,1+np.flatnonzero(np.diff(block[first[:-1]])),len(first)-1]
    res=[]
    for lo,hi in zip(rows[:-1],rows[1:]):
        l,r=first[lo],first[hi]
        ptr=first[lo:hi+1]-l
        x=group_center(counts[l:r],ptr)
        design=np.column_stack([x[:,:,0],w[ix[l:r]]-1.,group_center(y[ix[l:r]],ptr)])
        f=np.ascontiguousarray(x[:,:,1:].transpose(2,0,1))
        cross=f.transpose(0,2,1)@design
        sd=f.transpose(0,2,1)@f
        res.append(dict(block=block[l],n=r-l,scatter=design.T@design,
                        self_term=d[lo:hi].sum(axis=0),naive=naive[lo:hi].sum(axis=0),
                        mix=cross,signed=sd))
    return {k:np.array([t[k] for t in res]) for k in res[0]}


def verify(t,part,foot):
    ii=np.searchsorted(part['block'],t['block'])
    np.testing.assert_array_equal(part['block'][ii],t['block'])
    np.testing.assert_array_equal(part['sizes'][ii,0],t['n'])
    if not all(np.isfinite(v).all() for v in t.values()):
        raise ValueError('nonfinite thinned summaries')
    for j,k in enumerate(CHANNELS[foot]):
        truth=cs.project(part,foot,'main',k.lower(),'center','center')[ii]
        ix=[0,1,2,3,4,5+j]
        np.testing.assert_allclose(truth,t['scatter'][:,ix][:,:,ix],atol=5.e-7,rtol=2.e-9)
    for arr in [t['scatter'],t['self_term'],t['naive']-t['self_term']]:
        if np.min(np.linalg.eigvalsh(arr))<-1.e-7:
            raise ValueError('unexpected negative variance')
    return True


def run():
    start=monotonic()
    _,parts=cp.run()
    src=Path(tr.__file__)
    key=signature(Path(__file__),src,src.with_suffix('.cpp'),Path(cp.__file__),
                  Path(cg.__file__),rl.signature_key(),tr.SEED,tr.DRAWS)
    ref=sky=None
    result={}
    for tag in cg.TAGS:
        d=cg.source(tag)
        for foot in rl.FOOT:
            v=parts[foot,tag]
            data=d[d.block.isin(v['block'])]
            rows=[]
            for j,batch in enumerate(rl.batches(data)):
                path=FOLDER/f'{foot}_{tag}_{j:02d}.npz'
                ident=signature(key,tag,foot,j,*[batch[k].values for k in batch],v['scatter'])
                if not path.exists():
                    if ref is None:
                        sky=dict(act=rl.maps.release(),external=rl.sp.maps())
                        rl.maps.validate(sky['act'])
                        ref=tr.MarkedReference(cg.cd.spectra('cmass'))
                    a,y=observed(batch,foot,sky)
                    t=moments(a,y,ref)
                    verify(t,v,foot)
                    write_npz(path,ident=ident,**t)
                with np.load(path,allow_pickle=False) as z:
                    if str(z['ident'])!=ident:
                        raise ValueError('wrong thinning inputs')
                    rows.append({k:z[k] for k in z.files if k!='ident'})
            summary={k:np.concatenate([t[k] for t in rows]) for k in rows[0]}
            np.testing.assert_array_equal(summary['block'],v['block'])
            verify(summary,v,foot)
            print(tag,foot,len(summary['block']),summary['n'].sum(),round(monotonic()-start,2),flush=True)
            result[foot,tag]=summary
    return result


if __name__=='__main__':
    run()
