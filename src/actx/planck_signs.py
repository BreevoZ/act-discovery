"""X2b. Conditional sign tests of regional instrument differences with joint calibration."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from .planck_gap import REGIONS,MAPS,BANDS,GROUPS,load,COHORTS,collect,designs,OUT,merge_blocks,holm
from .planck_analysis import ORDERS
from .measure import sky_blocks

DRAWS=199999
SEED=801769


def net(d):
    return d.w/d.norm if hasattr(d,'norm') else d.net


def raw(q,v,d):
    """One column per mark, one row per independent sign in the basic test."""
    w=net(d)
    b=sky_blocks(q.ra.values,q.dec.values)
    ix,u=np.unique(b,return_inverse=True)
    np.testing.assert_allclose(np.bincount(u,weights=w),0.,atol=2.e-14)
    y=pd.DataFrame(w[:,None]*v.to_numpy(),index=b,columns=v.columns)
    return y.groupby(level=0).sum()


def compute():
    a,g=load()
    s=pd.read_csv(OUT/'pr4_gaps.csv')
    pieces=[]
    for sample in COHORTS:
        k=(a.cohort==sample)&a.joint
        q=a[k].reset_index(drop=True)
        v=collect(q,g[k])
        cols=[p+'_gap_'+t for p in MAPS for t in BANDS]
        for tag,d in designs(q):
            c=raw(q,v[cols],d)
            target=s[(s['sample']==sample)&(s.ordering==tag)]
            assert (target.field+'_gap_'+target.band).tolist()==cols
            np.testing.assert_allclose(c.sum(axis=0).values,target['diff'].values,atol=1.e-12)
            pieces.append(c.assign(sample=sample,ordering=tag,block=c.index))
        print(sample,len(q),flush=True)
    y=pd.concat(pieces,ignore_index=True)
    y.to_csv(OUT/'pr4_gap_raw.csv',index=False,float_format='%.14g')
    return y


def group(z,width,offset):
    idx=merge_blocks(z.block.values,width,offset)
    y=z.assign(cell=idx).groupby(['cell','sample','ordering']).sum(numeric_only=True)
    return y.drop(columns='block').unstack(['sample','ordering']).fillna(0.)


def whiten(v):
    """Project onto the column space of v after scaling, also valid for deficient rank."""
    s=np.sqrt(np.sum(v*v,axis=0))
    if np.min(s)<=0.:
        raise ValueError('Empty test')
    u,e,_=np.linalg.svd(v/s,full_matrices=False)
    keep=e>e.max()*1.e-10
    return u[:,keep],e.max()/e[keep].min()


def tests(w):
    h=[]
    meta=[]
    for p in MAPS:
        for group in GROUPS:
            cols=[(p+'_gap_'+t,k,order) for k in COHORTS for order in ORDERS for t in group]
            v=w[cols].to_numpy()
            u,cond=whiten(v)
            lev=(u*u).sum(axis=1)
            meta.append(dict(field=p,band='+'.join(group),groups=len(w),used=np.any(v!=0.,axis=1).sum(),
                             df=len(cols),rank=u.shape[1],condition=cond,lev_max=lev.max(),
                             lev_eff=lev.sum()**2/(lev@lev)))
            h.append(u)
    return h,pd.DataFrame(meta)


def simulations(h,n,seed):
    """Simulate Q for all tests using the same Rademacher draws. Include observed Q at row 0."""
    rng=np.random.default_rng(seed)
    u=np.column_stack(h)
    pos=np.r_[0,np.cumsum([v.shape[1] for v in h])[:-1]]
    result=np.empty((n+1,len(h)))
    for start in range(0,n+1,2000):
        end=min(n+1,start+2000)
        flips=rng.integers(0,2,size=(end-start,len(u)))*2.-1.
        if start==0:
            flips[0]=1.
        result[start:end]=np.add.reduceat(np.square(flips@u),pos,axis=1)
    return result


def calibrate(q):
    """One-sided upper-tail probabilities. Rank the observed row and all flips identically."""
    rank=rankdata(-np.round(q,10),method='max',axis=0)
    single=rank[0]/len(rank)
    adjust=np.mean(rank.min(axis=1)[:,None]<=rank[0],axis=0)
    return dict(Q=q[0],mean_null=q[1:].mean(axis=0),sd_null=q[1:].std(axis=0),
                p=single,holm=holm(single),min_p=adjust)


def run():
    y=compute()
    rows=[]
    for j,(width,offset) in enumerate(REGIONS):
        u=group(y,width,offset)
        matrices,meta=tests(u)
        n=DRAWS if j==0 else 49999
        q=simulations(matrices,n,SEED+j)
        out=meta.assign(width=width,offset=offset,seed=SEED+j,draws=n,**calibrate(q))
        rows.append(out)
        k=(out.field=='MV')&(out.band=='to400')
        print(out.loc[k,['groups','rank','lev_max','Q','p','holm','min_p']].to_string(index=False),flush=True)
    pd.concat(rows,ignore_index=True).to_csv(OUT/'pr4_gap_signs.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
