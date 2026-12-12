"""DESI tomography on the fixed ACT optical axes from the Q protocol."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .lrg_catalog import EDGES,coverage,keep
from .angular_analysis import regress,CENTRAL
from .index_test import orthogonal
from .inference import holm

DEG=32.
PARALLEL=np.array([np.cos(np.deg2rad(DEG)),np.sin(np.deg2rad(DEG))])
PERP=orthogonal(np.deg2rad(DEG))
BANDS=['near','wing','far']
RINGS={'center':(0.,2./60.),'inner':(2./60.,.2),'core':(.2,2.),'edge':(2.,3.),
       'in':(3.,8.),'out':(8.,24.),'around':(24.,45.),'outer':(45.,60.)}
MAIN=['in','out']
PRIMARY=[r+'_'+b for r in MAIN for b in BANDS]


def excess(x,totals,guard=2,weight=1,edges=EDGES,rings=None,both=True):
    """Observed counts less scaled expected counts. Conditioning on a footprint uses separate points."""
    other=3-guard
    assert guard in (1,2) and weight in (0,1,3,4)
    alpha=totals[0,weight]/totals[other,weight]
    terms={}
    lo=np.r_[0.,edges]
    for key,(a,b) in (RINGS if rings is None else rings).items():
        u,v=(np.flatnonzero(lo==s).item() for s in (a,b))
        parts=[]
        for j,w in [(0,1.),(other,alpha)]:
            d=x[:,j,u:v,:,:,weight].sum(axis=1)*w
            parts.append(d)
        for l,tag in enumerate(BANDS):
            for sign in ['both','back','front'] if both else ['both']:
                kk=key+'_'+tag+('' if sign=='both' else '_'+sign)
                A,B=[y[:,l,:].sum(axis=1) if sign=='both' else y[:,l,int(sign=='back')] for y in parts]
                terms[kk]=(A,B)
    return (pd.DataFrame({k:A-B for k,(A,B) in terms.items()}),
            pd.DataFrame({k:B for k,(A,B) in terms.items()}))


def projected(fit,table,variant,angle=DEG):
    n=fit['blocks']
    r=np.deg2rad(angle)
    v=np.array([np.cos(r),np.sin(r)])
    z=orthogonal(r)
    A=fit['B']
    S=fit['score'].reshape(n,len(table.columns),2)
    def each(tgt,prefix):
        d=A@tgt
        u=S@tgt
        var=u*u
        e=np.sqrt(var.sum(axis=0)*n/(n-1))
        e=np.where(e>1.e-14,e,np.nan)
        score=d/e
        p=2*t.sf(abs(score),n-1)
        with np.errstate(invalid='ignore',divide='ignore'):
            eff=var.sum(axis=0)**2/(var*var).sum(axis=0)
            dominance=var.max(axis=0)/var.sum(axis=0)
        return {prefix:d,prefix+'_se':e,prefix+'_t':score,prefix+'_p':p,prefix+'_eff':eff,prefix+'_max':dominance}
    cov=fit['cov']
    se=np.diag(cov).reshape(-1,2)**.5
    return pd.DataFrame(dict(variant=variant,quantity=table.columns,n=fit['n'],active=fit['used'],blocks=n,
                             mean=table.mean().values,angle=angle,logM=A[:,0],logM_se=se[:,0],
                             logN=A[:,1],logN_se=se[:,1],cov_MN=cov[::2,1::2].diagonal(),
                             **each(v,'along'),**each(z,'resid')))


def frame(a,x,totals,fields,variant,guard=2,req8=.6,req30=.7,weight=1,subset=None,full=False,
          angle=DEG,**fit_options):
    edges=EDGES[:x.shape[2]]
    assert edges[-1]>=30.
    c=coverage(x,edges=edges,guard=guard)
    use=keep(c,req8,req30)
    if subset is not None:
        use&=subset
    k=np.flatnonzero(use)
    b=a.iloc[k].reset_index(drop=True)
    e,r=excess(x[k],totals,guard=guard,weight=weight,rings=None if full else {v:RINGS[v] for v in MAIN},both=full,
               edges=edges)
    table=pd.concat([e,r.add_prefix('bg_'),fields.iloc[k].reset_index(drop=True)],axis=1)
    table['cover_8']=c[k,0]
    table['cover_30']=c[k,1]
    fit=regress(b,table,**fit_options)
    output=projected(fit,table,variant,angle=angle)
    output['background']=output.quantity.map(r.mean())
    output['fraction']=output.resid/output.background.replace(0.,np.nan)
    output['fraction_se']=output.resid_se/output.background.replace(0.,np.nan)
    output['zmin']=b.z.min()
    output['zmax']=b.z.max()
    output['cover30_mean']=c[k,1].mean()
    return output,fit,table,k


def main_tests(result):
    t=result.set_index('quantity').loc[PRIMARY].reset_index().copy()
    t['holm_6']=holm(t.resid_p)
    return t


def influence(fit,table,cols):
    use=[table.columns.get_loc(k) for k in cols]
    z=fit['score'].reshape(fit['blocks'],len(table.columns),2)[:,use]@PERP
    y=fit['B'][use]@PERP
    n=len(z)
    V=z.T@z*(n/(n-1))
    return y,V,z
