"""Y1. Honest matched-pair forecast risk with shared training and target derivatives."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .tomo_fit import folds,add,SECTORS,Prediction,predict
from .matched_analysis import holm
from .transfer_sky import load,sample,training,OUT
from .balance import build
from .measure import sky_blocks

LABELS=['photo','spec']
MOMENTS=['mean_x','mean_y','xy','xx','yy']
METRICS=['predicted','actual','residual','gain','slope','correlation','gain_centered',
         'slope_centered','rms_pred','rms_actual','mse_gain']


def moments(x,y):
    return np.column_stack([x,y,x*y,x*x,y*y])


def summary(h):
    x,y,xy,xx,yy=h
    c=xy-x*y
    a=xx-x*x
    b=yy-y*y
    return np.array([x,y,y-x,(2.*xy-xx)/yy,xy/xx,xy/np.sqrt(xx*yy),(2.*c-a)/b,
                     c/a,np.sqrt(xx),np.sqrt(yy),2.*xy-xx])


def push(f):
    h=f.values
    if h[3]<=h[0]**2 or h[4]<=h[1]**2:
        raise ValueError('No variation in pair differences')
    eps=1.e-20
    # All functions above are analytic near nondegenerate positive second moments.
    J=np.array([summary(h+1.j*eps*u).imag/eps for u in np.eye(len(h))])
    return Prediction(METRICS,summary(h),f.scores@J,f.blocks,f.direct@J,f.learned@J)


def pair_risk(cal,d,a,X,Y):
    i,j=d.i,d.j
    cells=sky_blocks(a.ra.values,a.dec.values)
    assert np.array_equal(cells[i],cells[j])
    k=folds(cells[i])
    delta=X[i]-X[j]
    x=(delta*cal.beta[k]).sum(axis=1)
    y=Y[i]-Y[j]
    f=d.evaluate_pairs(pd.DataFrame(moments(x,y),columns=MOMENTS))
    w=delta*d.u[:,None]
    W=np.zeros((SECTORS,5,X.shape[1]))
    W[:,0]=add(k,w,SECTORS)
    W[:,2]=add(k,w*y[:,None],SECTORS)
    W[:,3]=add(k,w*(2.*x[:,None]),SECTORS)
    b=np.union1d(cal.blocks,f.block)
    direct=np.zeros((len(b),5))
    learned=np.zeros_like(direct)
    direct[np.searchsorted(b,f.block)]=f.scores
    learned[np.searchsorted(b,cal.blocks)]=cal.change(W)
    pred=push(Prediction(MOMENTS,f.mean,direct+learned,b,direct,learned))
    return pred


def check(cal,d,a,X,Y,f):
    ref=predict(cal,d,a,X,Y)
    np.testing.assert_equal(ref.blocks,f.blocks)
    np.testing.assert_allclose(ref.values[-3:],f.values[:3],atol=1.e-12)
    np.testing.assert_allclose(ref.scores[:,-3:],f.scores[:,:3],atol=1.e-12)


def describe(d,r):
    G=d.meta['blocks']
    se=r.se()
    cf=np.sqrt(G/(G-1))
    fixed=cf*np.linalg.norm(r.direct,axis=0)
    fit=np.sqrt(len(r.blocks)/(len(r.blocks)-1))*np.linalg.norm(r.learned,axis=0)
    eff=np.sum(r.scores**2,axis=0)**2/np.sum(r.scores**4,axis=0)
    data=dict(n=d.n,support=d.meta['support'],pairs=d.meta['pairs'],blocks=G,
              union=len(r.blocks),max_target_weight=d.total.max(),pair_ess=d.meta['pair_ess'])
    # Use the smaller target-cell count for the t approximation.
    for j,key in enumerate(METRICS):
        val=r.values[j]
        target=1. if key.startswith('slope') else 0.
        z=(val-target)/se[j]
        p=t.cdf(z,G-1) if key=='predicted' else (t.sf(z,G-1) if key.startswith('gain') else 2.*t.sf(abs(z),G-1))
        yield dict(**data,quantity=key,value=val,se=se[j],fixed_se=fixed[j],trained_se=fit[j],
                   effective=eff[j],null=target,t=z,p=p)


def run():
    a,b,u,r=load()
    X,y,fit,diff,cal=training(a,u)
    labels=r.iloc[:len(a)]
    pred=(X*cal.beta[r.fold.values]).sum(axis=1)
    np.testing.assert_allclose(pred,r.forecast.values,atol=1.e-12)
    rows=[]
    scores=[]
    for kind in LABELS:
        k=sample(a,labels,kind)
        q=a[k].reset_index(drop=True)
        x=X[:len(a)][k]
        z=labels.MV_long.values[k]
        d=build(q,'logM',retain=True)
        f=pair_risk(cal,d,q,x,z)
        check(cal,d,q,x,z,f)
        rows.extend(dict(cohort=kind,**h) for h in describe(d,f))
        for name,tbl in [('target',f.direct),('training',f.learned),('full',f.scores)]:
            scores.append(pd.DataFrame(tbl,columns=f.names).assign(cohort=kind,part=name,block=f.blocks))
    s=pd.DataFrame(rows)
    primary=s.quantity.isin(['gain','predicted','residual'])
    assert primary.sum()==6
    s.loc[primary,'holm']=holm(s.loc[primary,'p'].values)
    print(s[['cohort','quantity','value','se','fixed_se','trained_se','effective','t','p','holm']].round(7).to_string(index=False))
    pd.concat(scores,ignore_index=True).to_csv(OUT/'transfer_scores.csv',index=False,float_format='%.12g')
    s.to_csv(OUT/'transfer_primary.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
