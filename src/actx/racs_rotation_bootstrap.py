"""Z111b. Spatial resampling with replacement and within-cell recentering in each draw."""
import numpy as np
from . import racs_anisotropy as m

REPS=1999
SEED=3639642


def refit(cells,xy,ncell,index):
    """Refit on duplicated rows. Give a repeated sky block the same cell labels."""
    k=cells[index]
    x=xy[index]
    n=np.bincount(k,minlength=ncell)
    t=np.zeros((ncell,x.shape[1]))
    np.add.at(t,k,x)
    z=x-t[k]/n[k,None]
    coef,_,rank,sv=np.linalg.lstsq(z[:,:-1],z[:,-1],rcond=1.e-10)
    if rank!=len(coef):
        return np.nan
    return coef[0]


def draws(ix,xy,blocks,rng,reps=REPS):
    group=np.unique(blocks,return_inverse=True)[1]
    n=int(group.max()+1)
    nc=int(ix.max()+1)
    lab=np.arange(len(group))
    values=[]
    for _ in range(reps):
        size=np.bincount(rng.integers(n,size=n),minlength=n)
        idx=np.repeat(lab,size[group])
        values.append(refit(ix,xy,nc,idx))
    return np.array(values)


def run():
    rng=np.random.default_rng(SEED)
    w=m.collect()
    ok,y=m.footprint(w,'act')
    out=[]
    for band in m.b.BANDS:
        g=ok&m.choose(w,band,1,'main')
        v=w[g]
        k,x=m.design(v,'main')
        h=m.p.fit(k,x,y[g])
        xy=np.column_stack([x,y[g,0]])
        np.testing.assert_allclose(h.value[0],refit(h.ix,xy,len(h.n),np.arange(len(k))),atol=1.e-10)
        for key,width,shift,reg in m.b.r.blocks(v):
            if (width,shift) not in [(12,0),(18,0),(0,0)] or key=='tile':
                continue
            est=draws(h.ix,xy,reg,rng)
            valid=est[np.isfinite(est)]
            if len(valid)<REPS*.99:
                raise ValueError('bootstrap rank')
            lo,med,hi=np.quantile(valid,[.0125,.5,.9875])
            point=h.value[0]
            row=dict(band=band,axis=key,width=width,groups=len(np.unique(reg)),n=len(v),
                     seed=SEED,reps=REPS,valid=len(valid),value=point,mean=valid.mean(),
                     median=med,sd=np.std(valid,ddof=1),low=lo,high=hi,basic_low=2.*point-hi,
                     basic_high=2.*point-lo,nonnegative=(valid>=0.).sum())
            print(band,key,width,np.round([point,lo,med,hi],4),flush=True)
            out.append(row)
    if len(out)!=6:
        raise ValueError('resampling grids')
    m.write('bootstrap',out)


if __name__=='__main__':
    run()
