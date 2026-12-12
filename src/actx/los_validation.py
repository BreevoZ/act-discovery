"""R1. Geographic and mass-dependence audits of the independent-angle test."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .los_measure import read,fields,measure,ANGULAR,Sky,keep,coverage
from .angular_analysis import regress,OUT,cut
from .lrg_stats import projected,PARALLEL,PERP,holm
from .source_test import stats
from .measure import sky_blocks
from .mark_shifts import SHIFTS
from .inference import random_sign_p
from .index_test import minimum
from .sky_jack import covariance

COLS=['in_tight','in_separated','out_separated']
AXES=np.array([PARALLEL,PERP,PERP])


def paired(a,f,flag,tag):
    X,Y,D=stats(a,f,flag)
    p=projected(D,f,tag)
    p['positive_n']=X['n']
    p['negative_n']=Y['n']
    return p


def angular(B,C):
    return minimum(B[:2],C[:4,:4],n=512)


def diagnostics(a,f,tag):
    fit=regress(a,f)
    cells,h=np.unique(sky_blocks(a.ra.values,a.dec.values),return_inverse=True)
    n=len(cells)
    h=h.ravel()
    B=fit['B']
    S=fit['score'].reshape(n,len(COLS),2)
    scores=(S*AXES).sum(axis=-1)
    y=(B*AXES).sum(axis=-1)
    w=fit['w']@AXES.T
    v=np.array([np.bincount(h,weights=x*x)/(x@x) for x in w.T]).T
    test=random_sign_p(scores+v*y[None,:],draws=99999,seed=781155)
    idx=np.argmax(scores[:,2]**2)
    q=angular(B,fit['cov'])
    deleted=[]
    distances=[]
    for j in range(n):
        keep=h!=j
        out=regress(a[keep],f[keep])
        deleted.append(out['B'])
        distances.append(angular(out['B'],out['cov'])['q'])
    deleted=np.array(deleted)
    values=(deleted*AXES).sum(axis=-1)
    jack=covariance(np.vstack([B.ravel(),deleted.reshape(n,-1)]))
    jack_q=angular(B,jack)
    V=covariance(np.vstack([y,values]))
    se=V.diagonal()**.5
    p=2*t.sf(abs(y/se),n-1)
    holm4=holm(np.r_[p,jack_q['p']])
    out=pd.DataFrame(dict(variant=tag,quantity=COLS,n=fit['n'],blocks=n,estimate=y,sign_p=test,
                          jack_se=se,jack_p=p,jack_holm=holm4[:3],min_delete=values.min(axis=0),
                          max_delete=values.max(axis=0),peak_cell=cells[idx],peak_delete=values[idx],
                          geometric_effective=1./(v*v).sum(axis=0),peak_leverage=v.max(axis=0)))
    out['common_q']=q['q']
    out['common_jack']=jack_q['q']
    out['common_jack_p']=jack_q['p']
    out['common_holm']=holm4[-1]
    out['q_min']=np.min(distances)
    out['q_max']=np.max(distances)
    out['q_peak_delete']=distances[idx]
    m=pd.DataFrame(dict(variant=tag,cell=cells,count=np.bincount(h),
                        mean_ra=np.bincount(h,weights=a.ra)/np.bincount(h),
                        mean_dec=np.bincount(h,weights=a.dec)/np.bincount(h),delete_q=distances))
    for j,name in enumerate(COLS):
        m[name+'_delete']=values[:,j]
        m[name+'_score']=scores[:,j]
        m[name+'_leverage']=v[:,j]
    return out,m,h!=idx


def rotations(a,f):
    out=[]
    sk=Sky()
    for delta in SHIFTS:
        x=measure(sk,a,delta)
        ok=keep(coverage(x,ANGULAR))
        shifted=fields(x,sk.totals,signed=False)[COLS]
        for name,g in [('same',f),('shift',shifted)]:
            est=regress(a[ok],g[ok])
            v=projected(est,g[ok],name)
            out.append(v.assign(delta=delta,q=angular(est['B'],est['cov'])['q']))
    return pd.concat(out,ignore_index=True)


def main():
    b,x,totals=read()
    g=fields(x,totals,signed=False)[COLS]
    jack=[]
    cells=[]
    interactions=[]
    for tag,q in [('north',b.north.values),('q2',~b.north.values)]:
        a=b[q].reset_index(drop=True)
        f=g[q].reset_index(drop=True)
        y,h,guard=diagnostics(a,f,tag)
        jack.append(y)
        cells.append(h)
        if tag=='north':
            for name,mask in [('full',np.ones(len(a),bool)),('trim',guard)]:
                u=paired(a[mask],f[mask],(a.mass<1.).values[mask],name+'_low_minus_high')
                interactions.append(u)
            v,_,_=diagnostics(a[guard],f[guard],'north_without_peak')
            jack.append(v)
            for name,mask in [('north_lo',a.mass<1.),('north_hi',a.mass>=1.)]:
                v,_,_=diagnostics(a[mask],f[mask],name)
                jack.append(v)
        interactions.append(paired(a,f,(a.source==1).values,tag+'_i_minus_no_i'))
    v=pd.concat(jack,ignore_index=True)
    v.to_csv(OUT/'los_robust.csv',index=False,float_format='%.12g')
    pd.concat(cells,ignore_index=True).to_csv(OUT/'los_deletes.csv',index=False,float_format='%.12g')
    out=pd.concat(interactions,ignore_index=True)
    out.to_csv(OUT/'los_interaction.csv',index=False,float_format='%.12g')
    print(v[['variant','quantity','estimate','sign_p','jack_se','min_delete','max_delete','common_holm']].round(4).to_string(index=False))
    print(out[['variant','quantity','resid','resid_se','resid_p']].round(4).to_string(index=False),flush=True)
    use=b.north.values
    shifts=rotations(b[use].reset_index(drop=True),g[use].reset_index(drop=True))
    shifts.to_csv(OUT/'los_shifts.csv',index=False,float_format='%.12g')
    print(shifts.groupby(['variant','quantity'])[['resid_t','along_t','q']].agg(['min','max']).round(3))


if __name__=='__main__':
    main()
