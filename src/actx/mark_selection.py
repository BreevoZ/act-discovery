"""Composition of isolation cuts, two-score checks and bright-tail diagnostics."""
import numpy as np
import pandas as pd
from .fetch import ROOT,DERIVED
from .mark_analysis import inputs
from .mark_stats import PRIMARY,run,local_residual,sums
from .inference import random_sign_p
from .measure import sky_blocks


def grouped_fit(g,X,Z,Y,area,sel,nmin=10):
    """Fit stratum-specific partial slopes. Aggregate using common harmonic weights."""
    n=len(g)
    grp=2*g+sel.astype(int)
    count=np.bincount(grp,minlength=2*(g.max()+1))
    cover=(count.reshape(-1,2)>=nmin).all(axis=1)
    keep=cover[g]
    u=grp[keep]
    R=local_residual(u,X[keep],np.column_stack([Z,Y])[keep])
    z,y=R[:,0],R[:,1:]
    v=np.bincount(u,weights=z*z,minlength=len(count))
    usable=cover&(v.reshape(-1,2)>1.e-5).all(axis=1)
    # Use a common information weight to average the per-stratum slopes.
    h=usable/(1./np.maximum(v[::2],1.e-5)+1./np.maximum(v[1::2],1.e-5))
    if not h.sum():
        raise ValueError('No paired strata')
    h/=h.sum()
    b=sums(u,y*z[:,None],len(count))/np.maximum(v,1.e-5)[:,None]
    w=h[u//2]*z/np.maximum(v[u],1.e-5)
    sign=2*(u%2)-1
    np.testing.assert_allclose((w*sign)@y,h@(b[1::2]-b[::2]),atol=2.e-10)
    infl=w[:,None]*(y-z[:,None]*b[u])
    m=len(np.unique(area[keep]))
    region=np.unique(area[keep],return_inverse=True)[1].ravel()
    def fit(scale):
        scores=sums(region,scale[:,None]*infl)
        return (w*scale)@y,np.sqrt((scores*scores).sum(axis=0)*m/(m-1))
    out=[fit((u%2==j).astype(float)) for j in range(2)]+[fit(sign)]
    p0=usable[g]&~sel
    p1=usable[g]&sel
    return dict(total=n,selected=int(sel.sum()),strata=usable.sum(),n0=p0.sum(),n1=p1.sum(),
                blocks=m),np.array(out)


def splits(a,obs,model,k,g,X,Z,blocks):
    cols=PRIMARY+['corrected','logN','S']
    Y=obs[cols].values[k]
    rows=[]
    for name,measure,radii in [('all',model['nearest'][k],[3.,4.,5.,6.]),
                               ('redshift',model['nearest_z'][k],[3.,5.,10.]),
                               ('act',model['act'][k],[5.,10.])]:
        for d in radii:
            sel=measure>=d
            n,ans=grouped_fit(g,X,Z,Y,blocks,sel)
            for j,col in enumerate(cols):
                rows.append(dict(neighbor=name,min_arcmin=d,quantity=col,**n,
                                 iso_mean_mass=a.mass.values[k[sel]].mean(),
                                 near_mean_mass=a.mass.values[k[~sel]].mean(),
                                 iso_high=(a.mass.values[k[sel]]>=1.5).mean(),
                                 near_high=(a.mass.values[k[~sel]]>=1.5).mean(),
                                 near=ans[0,0,j],near_se=ans[0,1,j],isolated=ans[1,0,j],isolated_se=ans[1,1,j],
                                 difference=ans[2,0,j],se=ans[2,1,j]))
    return pd.DataFrame(rows)


def robust(a,lens,obs):
    base=a.primary.values&(lens['baseline_mask']>.99)
    names=['cib4_contrast','baseline_main','tsznull_contrast','corrected','near_act']
    fields=obs[names].copy()
    for b in [3.,5.,8.,12.]:
        fields[f'clip_{b:.0f}']=fields.cib4_contrast.clip(-b,b)
    fields['clip_lens']=fields.baseline_main.clip(-.5,.5)
    fields['diff_map']=obs.cib4_contrast-obs.y4_contrast
    fields['beta_map']=obs.cib4_contrast-obs.cib2_contrast
    rows=[]
    for tag,opt in [('baseline',{}),('logN',dict(nuisance=('logN',))),
                    ('count',dict(score='logN')),('count_radius',dict(score='logN',nuisance=('S',))),
                    ('count_all',dict(score='logN',nuisance=('S','bcg'))),
                    ('count_bcg',dict(score='logN',nuisance=('bcg',))),
                    ('bcg',dict(score='bcg')),('bcg_all',dict(score='bcg',nuisance=('S','logN')))]:
        summary,p,meta=run(a,fields,base,tag,**opt)
        k,g,X,Z,pct,blocks=meta
        if tag=='baseline':
            # Zero-slope restricted residuals. Test sign symmetry at cell level.
            _,b=np.unique(blocks,return_inverse=True)
            Y=fields.values[k]
            y=local_residual(g,X,Y)
            terms=sums(b.ravel(),p['w'][:,None]*y)
            summary['sign_p']=random_sign_p(terms,199999,51626)
        rows.append(summary)
    return pd.concat(rows,ignore_index=True)


def main():
    a,lens,obs,model=inputs()
    with np.load(DERIVED/'mark_primary.npz') as z:
        k=z['index']
        np.testing.assert_equal(a.id.values[k],z['ids'])
        t=splits(a,obs,model,k,z['s'],z['X'],z['Z'],z['blocks'])
    t.to_csv(ROOT/'results/mark_isolation.csv',index=False,float_format='%.11g')
    print(t[t.quantity==PRIMARY[0]][['neighbor','min_arcmin','strata','n0','n1','iso_high',
          'near_high','near','isolated','difference','se']].round(6).to_string(index=False))
    q=robust(a,lens,obs)
    q.to_csv(ROOT/'results/mark_robust.csv',index=False,float_format='%.11g')
    print(q[q.quantity.isin(PRIMARY)][['variant','quantity','estimate','se','p','sign_p']].round(7).to_string(index=False))


if __name__=='__main__':
    main()
