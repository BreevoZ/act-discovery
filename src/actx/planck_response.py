"""X2f. Estimate relative PR4/ACT response from the same endpoints used for ordering."""
from dataclasses import dataclass
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t
from .planck_window import FIELDS,grid,maps,OUT,COHORTS,ORDERS,MAPS,sky_blocks,load
from .planck_power import uniform,filtered
from .planck_condition import BANDS
from .lensing import loc
from .matched_rank import Contrast,add
from .matched_analysis import holm
from .balance import build
from .ratios import fieller
from .response_rank import test_rank

WINDOWS={t:grid()[t] for t in BANDS}
CENTERS=['cell','raw']


@dataclass
class Effect:
    m: np.ndarray
    z: np.ndarray
    b: np.ndarray


def synthesize(ell,m,where):
    v=np.column_stack([filtered(ell,m,f,where) for f in WINDOWS.values()])
    return pd.DataFrame(v,columns=[k+'_'+t for t in WINDOWS for k in FIELDS])


def reference(ell,m):
    where,b=uniform()
    u=synthesize(ell,m,where)
    return u.groupby(b).mean()


def order(q,name):
    if name=='M':
        return Contrast(q,key='logM')
    return build(q,'bcg' if name.startswith('B') else 'logM',averages=True)


def even(d,y):
    if isinstance(d,Contrast):
        v=y.to_numpy()
        raw=add(d.cells,(d.d/d.norm)[:,None]*v,len(d.use))[d.use]
        m=raw.sum(axis=0)
        return m,raw-d.totals[:,None]*m
    f=d.evaluate(y,average=True)
    return f.mean,f.scores


def effects(q,y,ref,name):
    b=sky_blocks(q.ra.values,q.dec.values)
    d=order(q,name)
    u=d.evaluate(y)
    # The cell subtraction is common to both endpoints.
    h=ref.reindex(index=b).fillna(0.)
    if not np.isin(u.block,ref.index).all():
        raise ValueError('No reference for an active cell')
    for label in CENTERS:
        a,z=even(d,y-h.values if label=='cell' else y)
        m=np.stack([a,u.mean])
        v=np.stack([z,u.scores],axis=1)
        np.testing.assert_allclose(v.sum(axis=0),0.,atol=1.e-11)
        for k in WINDOWS:
            for p,x in MAPS.items():
                idx=[y.columns.get_loc(i+'_'+k) for i in [p,x]]
                yield (label,k,p),Effect(m[:,idx],v[:,:,idx],u.block)


def combine(effects,w):
    w=np.asarray(w)/np.sum(w)
    b=np.unique(np.concatenate([e.b for e in effects]))
    m=sum(k*e.m for k,e in zip(w,effects))
    z=np.zeros((len(b),)+m.shape)
    for k,e in zip(w,effects):
        z[np.searchsorted(b,e.b)]+=k*e.z
    return Effect(m,z,b)


def response(e):
    n=len(e.b)
    m,z=e.m,e.z
    s=z.reshape(n,-1)
    C=s.T@s*(n/(n-1))
    se=np.sqrt(C.diagonal())
    (p,a),(dp,da)=m
    kind,l,h=fieller(p,a,C[:2,:2],n)
    ratio=p/a
    beta=np.array([1.,-ratio])/a
    grad=np.r_[-da*beta,1.,-ratio]
    gap=dp-da
    r=dp-ratio*da
    rs=np.sqrt(grad@C@grad)
    W=z[:,1,0]-z[:,1,1]
    sg=np.sqrt((W@W)*n/(n-1))
    rank=test_rank(m,z)
    return dict(groups=n,pr4_mean=p,act_mean=a,pr4_order=dp,act_order=da,
            pr4_mean_se=se[0],act_mean_se=se[1],pr4_order_se=se[2],act_order_se=se[3],
            gain=ratio,gain_se=np.sqrt(beta@C[:2,:2]@beta),gain_set=kind,lo=l,hi=h,
            diff=gap,diff_se=sg,t0=gap/sg,residual=r,residual_se=rs,t=r/rs,p=2.*t.sf(abs(r/rs),n-1),
            rank=rank['q_low'],p_rank=rank['p'],p_strong=rank['p_strong'],
            rho=C[0,1]/(se[0]*se[1]),bracket=rank['gap'])


def run():
    start=monotonic()
    a,g=load()
    ell,m=maps()
    ref=reference(ell,m)
    ref.to_csv(OUT/'pr4_reference.csv',float_format='%.12g',index_label='block')
    store={}
    gaps=pd.read_csv(OUT/'pr4_gaps.csv').set_index(['sample','ordering','field','band'])
    for key in COHORTS:
        k=(a.cohort==key)&a.joint
        q=a[k].reset_index(drop=True)
        y=synthesize(ell,m,loc(q.ra.values,q.dec.values))
        np.testing.assert_allclose(y.MV_long,g.MV_long[k],atol=1.e-9)
        np.testing.assert_allclose(y.baseline_long,q.act_baseline_long_beam,atol=1.e-9)
        for name in ORDERS:
            for (cent,band,p),e in effects(q,y,ref,name):
                if band in ('long','400','low','middle'):
                    z=gaps.loc[(key,name,p,'to400' if band=='400' else band)]
                    np.testing.assert_allclose(e.m[1],z[['planck','act']].values,atol=1.e-10)
                store.setdefault((cent,band,p,name),{})[key]=e
        print(key,len(q),round(monotonic()-start,1),flush=True)
    var=pd.read_csv(OUT/'pr4_gaussian_se.csv').query('noise=="isotropic"').set_index(
        ['sample','ordering','field','band'])
    rows=[]
    cov=[]
    for (cent,band,p,name),data in store.items():
        w=[1./var.loc[(k,name,p,band),'model_se']**2 for k in COHORTS]
        data['pooled']=combine(list(data.values()),w)
        for key,e in data.items():
            meta=dict(centering=cent,band=band,field=p,ordering=name,sample=key)
            rows.append(dict(**meta,**response(e)))
            if cent=='cell' and key=='pooled':
                v=e.z.reshape(len(e.b),-1)
                C=v.T@v*len(e.b)/(len(e.b)-1)
                cov.append(dict(**meta,**{'V'+str(i)+str(j):C[i,j] for i in range(4) for j in range(i,4)}))
    f=pd.DataFrame(rows)
    z=(f.centering=='cell')&(f['sample']=='pooled')
    assert z.sum()==54
    for k in ['p','p_rank']:
        f.loc[z,'holm_'+k]=holm(f.loc[z,k].values)
    print(f[z&(f.ordering=='M')&(f.field=='MV')][['band','pr4_mean','act_mean','gain','lo','hi','t0','t',
                    'p_rank','holm_p','holm_p_rank']].round(5).to_string(index=False))
    f.to_csv(OUT/'pr4_response.csv',index=False,float_format='%.12g')
    pd.DataFrame(cov).to_csv(OUT/'pr4_response_cov.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
