"""Z8b. Sufficient statistics for a within-stratum projection at galaxy locations."""
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from . import cmass_grid as cg
from .compact import signature,write_npz

BASE=cg.rl.vd.FOLDER/'compact'/'cmass_projection'
OUT=cg.OUT


def centered(x,groups):
    n=np.bincount(groups)
    if n.min()<1:
        raise ValueError('empty conditioning group')
    y=np.empty_like(x)
    for i,v in enumerate(x.T):
        y[:,i]=v-(np.bincount(groups,v)/n)[groups]
    return y


def quantities(a,x):
    w,_,active,h=cg.rl.lr.strata(a)
    m=w-1.
    u=centered(x,h)
    ids=np.r_[0,1+np.flatnonzero(np.diff(a.block.values)),len(a)]
    blocks=[]
    scatter=[]
    sizes=[]
    for l,r in zip(ids[:-1],ids[1:]):
        if r-l<300:
            continue
        y=np.column_stack([u[l:r],m[l:r]])
        s=y.T@y
        np.testing.assert_allclose(s[-1,:-1],m[l:r]@x[l:r],atol=1.e-9,rtol=2.e-10)
        blocks.append(a.block.iloc[l])
        scatter.append(s)
        sizes.append([r-l,active[l:r].sum(),len(np.unique(h[l:r]))])
    if not blocks:
        return {}
    return dict(block=np.asarray(blocks),scatter=np.stack(scatter),sizes=np.array(sizes))


def matrix_rows(d,foot,sky,ref):
    a,w,where=cg.rl.sightlines(d,foot,sky)
    if w is None or not (w[:,0]>0).any():
        return None,None
    keep=(w[:,0]>0)
    a=a.loc[keep]
    w=w[keep]
    c=where.reshape(-1,w.shape[1],2)[keep].reshape(-1,2)
    x,u,_=cg.optical(a,w,ref)
    y,v=cg.lensing(foot,sky,np.ascontiguousarray(c[np.flatnonzero(w)]),w)
    return a,np.column_stack([x,y,u,v])


def check(part,old):
    ix=np.searchsorted(old['block'],part['block'])
    np.testing.assert_array_equal(old['block'][ix],part['block'])
    np.testing.assert_array_equal(old['n'][ix],part['sizes'][:,0])
    np.testing.assert_array_equal(old['active'][ix],part['sizes'][:,1])
    truth=old['sums'][ix,2]
    val=part['scatter'][:,-1,:-1]
    np.testing.assert_allclose(truth,val,atol=5.e-7,rtol=2.e-8)
    if not np.isfinite(part['scatter']).all():
        raise ValueError('invalid projection')
    return np.abs(truth-val).max()


def run():
    start=monotonic()
    manifest=pd.read_csv(OUT/'cmass_manifest.csv')
    key=signature(cg.dependencies(),Path(__file__),Path(cg.__file__),OUT/'cmass_manifest.csv')
    grids={foot:cg.data(manifest,'grid',foot) for foot in cg.rl.FOOT}
    out={}
    sky=ref=None
    for tag in cg.TAGS:
        data=cg.source(tag)
        for foot in cg.rl.FOOT:
            old=cg.data(manifest,tag,foot)
            grid=grids[foot]
            use=np.intersect1d(old['block'],grid['block'][grid['coverage']>=30])
            d=data[data.block.isin(use)]
            frames=[]
            error=[]
            for j,batch in enumerate(cg.rl.batches(d)):
                target=BASE/f'{tag}_{foot}_{j:02d}.npz'
                ident=signature(key,tag,foot,j,*[batch[k].values for k in batch])
                if not target.exists():
                    if sky is None:
                        sky=dict(act=cg.rl.maps.release(),external=cg.rl.sp.maps())
                        cg.rl.maps.validate(sky['act'])
                        ref=cg.reference_sample()
                    a,x=matrix_rows(batch,foot,sky,ref)
                    if a is None:
                        raise ValueError('missing sample')
                    blob=quantities(a,x)
                    check(blob,old)
                    write_npz(target,ident=ident,**blob)
                with np.load(target,allow_pickle=False) as f:
                    if str(f['ident'])!=ident:
                        raise ValueError('stale CMASS centered moments')
                    t={k:f[k] for k in ('block','scatter','sizes')}
                error.append(check(t,old))
                frames.append(t)
            combined={k:np.concatenate([t[k] for t in frames]) for k in frames[0]}
            np.testing.assert_array_equal(combined['block'],use)
            out[foot,tag]=combined
            print(tag,foot,'max abs mark error',max(error),'seconds',round(monotonic()-start,2),flush=True)
    return grids,out


if __name__=='__main__':
    run()
