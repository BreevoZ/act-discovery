"""Paired DESI window comparison at shared optical coordinates."""
import numpy as np
import pandas as pd
from .lrg_center import read,EDGES,RADII,OUT
from .lrg_catalog import keep,coverage,Sky
from .lrg_analysis import inputs
from .lrg_stats import excess,projected,PRIMARY,MAIN,RINGS,PERP,regress,holm
from .bridge_measure import atomic
from .fetch import DERIVED

TESTS=['change_in_wing','change_out_wing','spec_in_wing','spec_out_wing']


def combined(a,f,x,t):
    j,m,spec,h=read(a)
    b=a.iloc[j].copy().reset_index(drop=True)
    b['zs']=m[:,2]
    b['disp']=(b.z-b.zs)/(1.+b.zs)
    b['disp_abs']=abs(b.disp)
    b['disp2']=b.disp**2
    b['d1']=m[:,0]
    b['d2']=m[:,1]
    pieces=[]
    fine={}
    for l,(name,u) in enumerate([('photo',x[j]),('spec',spec)]):
        e,r=excess(u,t,rings={k:RINGS[k] for k in MAIN})
        parts=e.add_prefix(name+'_')
        values=h[l,:,:,:,0]-h[l,:,:,:,1]
        for k,ring in enumerate(MAIN):
            for z,(lo,hi) in zip(['near','wing','far'],[(0.,.025),(.025,.08),(.08,1.)]):
                mid=.5*(EDGES[:-1]+EDGES[1:])
                use=(abs(mid)>=lo)&(abs(mid)<hi)
                np.testing.assert_allclose(values[:,k,use].sum(axis=1),e[ring+'_'+z],atol=1.e-9)
            for i in range(values.shape[2]):
                fine[f'{name}_{ring}_{i}']=values[:,k,i]
        pieces.append(parts)
    y=pd.concat(pieces,axis=1)
    d=y[['photo_'+q for q in PRIMARY]].values-y[['spec_'+q for q in PRIMARY]].values
    np.testing.assert_allclose(d.reshape(-1,2,3).sum(axis=2),0.,atol=1.e-9)
    changes=pd.DataFrame(d,columns=['change_'+q for q in PRIMARY])
    y=pd.concat([y,changes,f.iloc[j].reset_index(drop=True)],axis=1)
    y['error']=b.disp
    y['absolute_error']=b.disp_abs
    y['large_error']=((abs(b.z-b.zs)/(1.+b.z))>=.025).astype(float)
    ok=(b.d1.values<1.)&(b.d2.values>=1.)
    return j,b,y,ok,pd.DataFrame(fine)


def redshift_hist(b,h):
    estimates=projected(regress(b,h),h,'primary')
    rec=[]
    for row in estimates.itertuples():
        kind,ring,i=row.quantity.split('_')
        i=int(i)
        rec.append(dict(kind=kind,ring=ring,lo=EDGES[i],hi=EDGES[i+1],mean=row.mean,along=row.along,
                        along_se=row.along_se,resid=row.resid,resid_se=row.resid_se))
    return pd.DataFrame(rec)


def main():
    a,f,x,t=inputs()
    j,b,y,ok,h=combined(a,f,x,t)
    model=regress(b[ok],y[ok])
    out=projected(model,y[ok],'primary')
    primary=out.set_index('quantity').loc[TESTS].reset_index()
    primary['holm_4']=holm(primary.resid_p)
    primary.to_csv(OUT/'center_primary.csv',index=False,float_format='%.12g')
    print(primary[['quantity','n','active','blocks','mean','resid','resid_se','resid_p','holm_4']].round(6).to_string(index=False),flush=True)
    print(out[out.quantity.isin(['photo_'+k for k in PRIMARY]+['spec_'+k for k in PRIMARY])][
          ['quantity','mean','along','resid','resid_se','resid_p']].round(6).to_string(index=False))
    cols=['photo_'+k for k in PRIMARY]+['spec_'+k for k in PRIMARY]
    score=model['score'].reshape(model['blocks'],len(y.columns),2)[:,y.columns.get_indexer(cols)]@PERP
    covariance=(score.T@score)*len(score)/(len(score)-1)
    pd.DataFrame(covariance,columns=cols,index=cols).to_csv(OUT/'center_cov.csv',float_format='%.12g')
    redshift_hist(b[ok],h[ok]).to_csv(OUT/'center_hist.csv',index=False,float_format='%.12g')
    atomic(DERIVED/'center_primary.npz',index=j[ok],ids=b.id.values[ok],zs=b.zs.values[ok],
           S=score,columns=np.array(cols),w=model['w'],B=model['B'][y.columns.get_indexer(cols)])
    settings=[('tight',(b.d1<.25)&(b.d2>=.25),{}),('wide',(b.d1<2.)&(b.d2>=2.),{}),
              ('i',ok&(b.source==1),{}),('no_i',ok&(b.source==2),{}),
              ('lo_z',ok&(b.z<=.9),{}),('hi_z',ok&(b.z>.9),{}),
              ('interior',ok&b.z.between(.73,1.)&b.zs.between(.45,1.04),{}),
              ('secure',ok&(abs((b.z-b.zs)/(1.+b.z))<.025),{}),
              ('high_error',ok&(abs((b.z-b.zs)/(1.+b.z))>=.025),{}),
              ('extra',ok,dict(extra=('zs','disp_abs','disp2'))),('one',ok,dict(parts=6)),
              ('six',ok,dict(parts=1)),('blocks12',ok,dict(width=12.,parts=6)),('shift_grid',ok,dict(offset=3.))]
    checks=[out]
    for tag,q,opt in settings:
        fit=regress(b[q],y[q],**opt)
        checks.append(projected(fit,y[q],tag))
    nomatch=keep(coverage(x))
    nomatch[j[ok]]=False
    excess0=excess(x[nomatch],t,rings={k:RINGS[k] for k in MAIN})[0]
    u=pd.concat([excess0.add_prefix('photo_'),f[nomatch].reset_index(drop=True)],axis=1)
    checks.append(projected(regress(a[nomatch],u),u,'unmatched'))
    total=pd.concat(checks,ignore_index=True)
    total.to_csv(OUT/'center_checks.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
