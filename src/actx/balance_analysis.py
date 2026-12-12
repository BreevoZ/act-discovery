"""V2. Match ordering in B at balanced m, and m at balanced B. Include the fitted tilt."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .balance import build,joint
from .response_rank import test_rank
from .matched_analysis import basic,frame,OUT,holm
from .matched_maps import load,COHORTS

ORDER=['bcg','logM']
CENTRAL=['cib4_core','baseline_long_beam']


def evaluate(fits,marks=CENTRAL):
    A,s,blocks=joint(fits,marks)
    n=len(blocks)
    cov=(s.reshape(n,4).T@s.reshape(n,4))*n/(n-1)
    se=np.sqrt(cov.diagonal()).reshape(2,2)
    pa=t.sf(A[0,0]/se[0,0],n-1)
    pb=t.cdf(A[1,1]/se[1,1],n-1)
    q=test_rank(A,s,tol=1.e-7)
    out=dict(blocks=n,y_B=A[0,0],y_B_se=se[0,0],y_M=A[0,1],y_M_se=se[0,1],
             k_B=A[1,0],k_B_se=se[1,0],k_M=A[1,1],k_M_se=se[1,1],
             p_B=pa,p_M=pb,p_joint=max(pa,pb),rank=q['q_low'],gap=q['gap'],p_rank=q['p'])
    inv=np.sqrt(cov.diagonal())
    for j,label in enumerate(['y','k']):
        i=j*2
        out['corr_'+label]=cov[i,i+1]/(inv[i]*inv[i+1])
        out[label+'_diff']=A[j,0]-A[j,1]
        out[label+'_diff_se']=np.sqrt(cov[i,i]+cov[i+1,i+1]-2*cov[i+1,i])
    return out,cov


def residual_distribution(a,rank,design):
    q=design
    key='logM' if rank=='bcg' else 'bcg'
    data=a[key].values
    v,idx=np.unique(data,return_inverse=True)
    suffix='logM' if key=='logM' else 'bcg'
    left=np.bincount(idx[q.i],weights=q.u,minlength=len(v))
    right=np.bincount(idx[q.j],weights=q.u,minlength=len(v))
    return dict(KS=np.max(np.abs(np.cumsum(left-right))),total_variation=abs(left-right).sum()/2,
                order_delta=q.net@a[rank].values,
                control_delta=q.net@data,control_second=q.net@(data**2),control=suffix)


def outcomes(a,g):
    data=frame(a,g)
    data['bcg2']=(a.bcg.values-11.5)**2
    data['logM2']=a.logM.values**2
    return data


def run():
    prim=[]
    balances=[]
    info=[]
    outcomes_all=[]
    raw_cov=[]
    for name in COHORTS:
        a,g=load(name)
        y=outcomes(a,g)
        k=basic(a)
        x=a[k].reset_index(drop=True)
        y=y[k].reset_index(drop=True)
        print(name,len(x),flush=True)
        results=[]
        for order in ORDER:
            d=build(x,order)
            meta=dict(cohort=name,ordering=order)
            info.append(dict(**meta,**d.meta,**residual_distribution(x,order,d)))
            print(order,'effective pairs',round(d.meta['pair_ess']),
                  'condition',round(d.condition,2),'max pair',d.u.max(),'max imbalance',d.meta['max_bias'],flush=True)
            for label,r,w in zip(d.names,d.raw,d.achieved):
                balances.append(dict(**meta,term=label,initial=r,after=w))
            v=d.evaluate(y)
            results.append(v)
            f=v.table()
            # Do not run inference on variables balanced exactly or constant outcomes.
            burn=(f.se<1.e-12)|f.field.isin(['z',info[-1]['control']])
            f.loc[burn,['t','p','lo','hi','frac_max','effective']]=np.nan
            outcomes_all.append(f.assign(**meta))
            del d
        v,c=evaluate(results)
        prim.append(dict(cohort=name,**v))
        labels=['y_B','y_M','k_B','k_M']
        for j,label in enumerate(labels):
            raw_cov.append(dict(cohort=name,quantity=label,**dict(zip(labels,c[j]))))
        print(name,v,flush=True)
    p=pd.DataFrame(prim)
    p[['holm_joint','holm_rank']]=holm(p[['p_joint','p_rank']].values.ravel()).reshape(-1,2)
    print(p[['cohort','y_B','y_M','k_B','k_M','rank','p_joint','holm_joint','p_rank','holm_rank']].round(7).to_string(index=False))
    for tag,r in [('primary',p),('cov',raw_cov),('weights',info),('residual',balances),('fields',pd.concat(outcomes_all))]:
        pd.DataFrame(r).to_csv(OUT/('balance_'+tag+'.csv'),index=False,float_format='%.12g')


if __name__=='__main__':
    run()

