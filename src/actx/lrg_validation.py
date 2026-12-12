"""Displaced spectroscopic counts, jackknife, sign diagnostics and exact Poisson influence."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import t
from .angular_analysis import regress,OUT
from .lrg_analysis import inputs
from .lrg_catalog import Sky,catalog,coverage,keep,EDGES,ARCMIN
from .lrg_stats import frame,PRIMARY,PERP,projected,influence
from .mark_shifts import SHIFTS
from .inference import random_sign_p,holm
from .measure import sky_blocks
from .robustness import xyz
from .sky_jack import covariance
from .mark_stats import sums


def shift(a,x,totals):
    initial=keep(coverage(x))
    u=a.iloc[np.flatnonzero(initial)].reset_index(drop=True)
    h=x[initial]
    fields=pd.DataFrame(index=range(len(u)))
    sk=Sky()
    np.testing.assert_equal(totals,sk.totals)
    moved=[]
    for dra in SHIFTS:
        # The same unshifted sky terms and redshifts are used in both fits.
        data=sk.counts(u,delta=dra,edges=EDGES[:-2])
        ok=keep(coverage(data,edges=EDGES[:-2]))
        for tag,current in [('matched',h),('displaced',data)]:
            z=frame(u,current,totals,fields,tag,subset=ok)[0]
            assert (z.n==ok.sum()).all()
            moved.append(z[z.quantity.isin(PRIMARY)].assign(shift=dra))
    return pd.concat(moved,ignore_index=True)


def refit(a,g,fit):
    y,C,z=influence(fit,g,PRIMARY)
    q=fit['w']@PERP
    cells,h=np.unique(sky_blocks(a.ra.values,a.dec.values),return_inverse=True)
    h=h.ravel()
    n=len(cells)
    g=g[PRIMARY]
    np.testing.assert_allclose(y,q@g.values,atol=1.e-11)
    # The restricted model removes the optical residual regressor.
    # w times its own (FWL) regressor gives pointwise leverage in this one dimension.
    v=sums(h,q*q)/(q@q)
    null=z+v[:,None]*y
    np.testing.assert_allclose(null.sum(axis=0),y,atol=1.e-11)
    signs=random_sign_p(null,draws=99999,seed=77105)
    deleted=np.array([regress(a[h!=j],g[h!=j])['B']@PERP for j in range(n)])
    jack=covariance(np.vstack([y,deleted]))
    se=np.sqrt(np.diag(jack))
    p=2*t.sf(abs(y/se),n-1)
    jerk=(deleted-deleted.mean(axis=0))**2
    return pd.DataFrame(dict(quantity=PRIMARY,resid=y,score_se=np.sqrt(np.diag(C)),
                             jk_se=se,jk_p=p,jk_holm=holm(p),jk_min=deleted.min(axis=0),
                             jk_max=deleted.max(axis=0),jk_max_fraction=jerk.max(axis=0)/jerk.sum(axis=0),
                             sign_p=signs,sign_holm=holm(signs),peak_leverage=v.max(),
                             effective=1./(v@v)))


def shot(a,weights,rows,totals,batch=200000):
    """Sum all per-galaxy influences before squaring. Normalize data and randoms jointly."""
    tree=cKDTree(xyz(a.ra.values,a.dec.values))
    z=a.z.values
    rr=(2*np.sin(.5*ARCMIN*np.array([3.,8.,24.])))
    n=len(PRIMARY)
    # Sufficient statistics in the random normalization influence calculation.
    parts=np.zeros((2,3,n))
    naive=np.zeros((2,n))
    pairs=np.zeros(2,int)
    for j in range(0,len(rows),batch):
        u=rows[j:j+batch]
        for l in range(2):
            g=u[(u[:,5]==l)&(u[:,1]>=a.dec.min()-.401)&(u[:,1]<=a.dec.max()+.401)]
            if not len(g):
                continue
            near=tree.sparse_distance_matrix(cKDTree(xyz(g[:,0],g[:,1])),rr[-1],output_type='ndarray')
            i,b,d=near['i'],near['j'],near['v']
            use=(d>=rr[0])&(d<rr[-1])
            i,b,d=i[use],b[use],d[use]
            cat=3*(d>=rr[1])+np.digitize(abs(g[b,2]-z[i])/(1.+z[i]),[.025,.08])
            h=weights[i]*g[b,3]
            # C_j=sum_{targets in ring j} w_i * weight_lrg
            H=np.bincount(b*n+cat,weights=h,minlength=len(g)*n).reshape(len(g),n)
            parts[l,0]+=H.sum(axis=0)
            parts[l,1]+=(H*H).sum(axis=0)
            parts[l,2]+=g[:,3]@H
            naive[l]+=np.bincount(cat,weights=h*h,minlength=n)
            pairs[l]+=len(i)
    alpha=totals[0,1]/totals[1,1]
    r=parts[1,0]/totals[1,1]
    base=parts[:,1]-2*r[None,:]*parts[:,2]+r[None,:]**2*totals[:2,2,None]
    assert (base>=0).all()
    return pd.DataFrame(dict(quantity=PRIMARY,observed=parts[0,0]-alpha*parts[1,0],
                             pairs_data=pairs[0],pairs_random=pairs[1],data_se=np.sqrt(base[0]),
                             random_se=alpha*np.sqrt(base[1]),shot_se=np.sqrt(base[0]+alpha**2*base[1]),
                             no_repeats_se=np.sqrt(naive[0]+alpha**2*naive[1])))


def main():
    start=monotonic()
    a,g,x,t=inputs()
    frame0,fit,tab,k=frame(a,x,t,g,'primary')
    u=a.iloc[k].reset_index(drop=True)
    check=refit(u,tab,fit)
    direct=shot(u,fit['w']@PERP,catalog(),t)
    np.testing.assert_allclose(direct.observed,check.resid,atol=1.e-10)
    checks=check.merge(direct,on='quantity',validate='one_to_one')
    checks.to_csv(OUT/'lrg_noise.csv',index=False,float_format='%.12g')
    print(checks[['quantity','score_se','jk_se','jk_holm','sign_holm','data_se','random_se','shot_se']].round(6))
    print('noise tests',round(monotonic()-start,1),flush=True)
    sims=shift(a,x,t)
    sims.to_csv(OUT/'lrg_shifts.csv',index=False,float_format='%.12g')
    print(sims.groupby(['quantity','variant']).resid_t.agg(['mean','min','max']).round(3))
    print('runtime',round(monotonic()-start,1))


if __name__=='__main__':
    main()
