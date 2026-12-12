"""O1–O2. Confirmatory high-redshift differences and held-out regression errors."""
import numpy as np
import pandas as pd
from .member_maps import inputs
from .member_risk import risk
from .mark_stats import PRIMARY,observables,run,holm
from .bridge_measure import atomic
from .fetch import ROOT,DERIVED


def main():
    a,y,lens=inputs()
    obs=observables(a,y,lens).drop(columns='cibdeproj_main')
    ok=lens['baseline_mask']>.99
    out=[]
    family=[]
    for name,mark,nuisance in [('count','logN',()),('bcg','bcg',()),('bcg_given','bcg',('logN','S'))]:
        df,info,meta=run(a,obs,ok,tag=name,score=mark,nuisance=nuisance)
        k,g,X,Z,pct,blocks=meta
        if name=='count':
            sample=k
            atomic(DERIVED/'member_primary.npz',ids=a.id.values[k],index=k,pct=pct,score=Z,
                   weight=info['w'],s=g,blocks=blocks,X=X)
            labels=list(obs)+['mean_'+c for c in obs]
            pd.DataFrame(info['cov'],index=labels,columns=labels).to_csv(
                ROOT/'results/member_cov.csv',float_format='%.12g')
        else:
            np.testing.assert_equal(k,sample)
        out.append(df)
        for key in PRIMARY if name=='count' else PRIMARY[:1]:
            row=df[df.quantity==key].iloc[0]
            family.append(dict(test=name,quantity=key,n=row.n,blocks=row.blocks,estimate=row.estimate,se=row.se,
                               lo=row.lo,hi=row.hi,p=row.p,predicted=-1 if name=='bcg' else 1))
    pd.concat(out,ignore_index=True).to_csv(ROOT/'results/member_slopes.csv',index=False,float_format='%.11g')
    t=obs[PRIMARY].iloc[sample].reset_index(drop=True)
    gaps,pred=risk(a.iloc[sample].reset_index(drop=True),t)
    gaps.to_csv(ROOT/'results/member_risk.csv',index=False,float_format='%.11g')
    atomic(DERIVED/'member_predictions.npz',ids=a.id.values[sample],y=t.values,keys=np.array(PRIMARY),**pred)
    for key in PRIMARY:
        row=gaps[(gaps.baseline=='base')&(gaps.proposed=='extended')&(gaps.quantity==key)].iloc[0]
        family.append(dict(test='risk',quantity=key,n=row.n,blocks=row.blocks,estimate=row.estimate,se=row.se,
                           lo=row.lo,hi=row.hi,p=row.p,predicted=1))
    confirm=pd.DataFrame(family)
    confirm['holm_6']=holm(confirm.p)
    confirm['passes']=(confirm.holm_6<.05)&(confirm.predicted*confirm.estimate>0)
    confirm.to_csv(ROOT/'results/member_primary.csv',index=False,float_format='%.12g')
    print(confirm.to_string(index=False))
    print(gaps[['baseline','proposed','quantity','mse_base','mse_new','fraction','fraction_se','p']].to_string(index=False))


if __name__=='__main__':
    main()
