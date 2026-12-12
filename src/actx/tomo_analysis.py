"""V5. Held-out prediction of negative long-band ACT contrasts on the DESI sky."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .tomo_maps import read,tracer,convergence,FOLDER,NZ,OUT,atomic
from .tomo_fit import calibrate,predict,gain,folds,SECTORS
from .trace_analysis import designs
from .ratios import fieller
from .matched_analysis import holm

TARGETS=['photo','spec']


def sample(a,label,area='test'):
    if area not in ['test','outside','both']:
        raise ValueError('Unknown area')
    if area=='both':
        k=np.ones(len(a),bool)
    else:
        k=a[area].values
    return k&(a.spec.values==int(label=='spec'))


def prepared(a,u,name='baseline',choice=1,band='long',split='mean',train=None):
    x=tracer(u,choice)
    y,m=convergence(u,name)
    if band=='long':
        x=x.sum(axis=2)
        y=y.sum(axis=1)
    elif band=='both':
        x=x.reshape(len(u),NZ*2,x.shape[3])
        y=y.sum(axis=1)
    elif band in ['low','middle']:
        j=int(band=='middle')
        x=x[:,:,j]
        y=y[:,j]
    else:
        raise ValueError('Band unspecified')
    good=(m>.99)&np.isfinite(y)
    fit=good&(np.arange(len(u))>=len(a))
    if train is not None:
        fit[len(a):]&=train
    diff=.5*(x[:,:,0]-x[:,:,1]) if x.shape[2]==2 else None
    if split=='mean':
        X=x.mean(axis=-1)
    elif split in ['first','second']:
        X=x[:,:,int(split=='second')]
    elif split=='null':
        X=diff
    else:
        raise ValueError('Unknown split')
    return X,y,good[:len(a)],fit,diff


def calibrations(u,X,y,correct,fit,diff,**kw):
    block=u.block.values
    return calibrate(block[fit],X[fit],y[fit],difference=diff[fit] if correct else None,**kw)


def summary(q):
    B=len(q.blocks)
    se=q.se()
    j=q.index('predicted')
    k=q.values[j]
    out=dict(blocks=B,pred=k,pred_se=se[j],pred_t=k/se[j],
             pred_p=t.cdf(k/se[j],B-1),direct_se=np.linalg.norm(q.direct[:,j])*np.sqrt(B/(B-1)),
             trained_se=np.linalg.norm(q.learned[:,j])*np.sqrt(B/(B-1)))
    if 'actual' not in q.names:
        return out
    i=q.index('actual')
    l=q.index('residual')
    v=q.cov([j,i])
    a,r=q.values[[i,l]]
    typ,lo,hi=fieller(k,a,v,B)
    np.testing.assert_allclose(k+r,a,atol=5.e-12)
    np.testing.assert_allclose(q.scores[:,j]+q.scores[:,l],q.scores[:,i],atol=5.e-12)
    return dict(**out,actual=a,actual_se=se[i],actual_t=a/se[i],remaining=r,remaining_se=se[l],
                remaining_t=r/se[l],remaining_p=2*t.sf(abs(r/se[l]),B-1),
                corr=v[0,1]/(se[j]*se[i]),ratio=k/a,ratio_set=typ,ratio_lo=lo,ratio_hi=hi)


def details(q,info):
    B=len(q.blocks)
    sd=q.se()
    return [dict(**info,quantity=k,value=v,se=s,t=v/s,direct_se=d,training_se=l) for
            k,v,s,d,l in zip(q.names,q.values,sd,np.linalg.norm(q.direct,axis=0)*np.sqrt(B/(B-1)),
                             np.linalg.norm(q.learned,axis=0)*np.sqrt(B/(B-1)))]


def main():
    a,b,u=read()
    X,y,good,fit,difference=prepared(a,u)
    cal=calibrations(u,X,y,False,fit,difference)
    calibration=[]
    for j in range(SECTORS):
        for h in range(NZ):
            s=np.linalg.norm(cal.delta[j,:,h])*np.sqrt(len(cal.blocks)/(len(cal.blocks)-1))
            calibration.append(dict(sector=j,z0=(4+h)/10.,z1=(5+h)/10.,n=(cal.counts@cal.train[j]),
                blocks=cal.train[j].sum(),value=cal.beta[j,h],se=s,eigen_min=cal.eigen[j].min(),
                eigen_max=cal.eigen[j].max()))
    block=u.block.values
    n=len(a)
    gains=[dict(region='calibration',**gain(cal,block[fit],X[fit],y[fit]))]
    rows=[]
    contrasts=[]
    checks=[]
    for area in ['test','outside','both']:
        for label in TARGETS:
            k=sample(a,label,area)
            target=a[k].reset_index(drop=True)
            z=X[:n][k]
            actual=None
            if area=='test':
                assert good[k].all()
                actual=y[:n][k]
                gains.append(dict(region=label,**gain(cal,block[:n][k],z,actual)))
            for o,d in designs(target):
                f=predict(cal,d,target,z,actual)
                np.testing.assert_allclose(f.scores[:,:NZ].sum(axis=1),f.scores[:,NZ],atol=5.e-13)
                np.testing.assert_allclose(f.values[:NZ].sum(),f.values[NZ],atol=5.e-13)
                info=dict(cohort=label,area=area,ordering=o,n=len(target),pairs=d.meta['pairs'])
                row=dict(**info,**summary(f))
                rows.append(row)
                contrasts+=details(f,info)
                if area=='test' and o=='M_at_B':
                    checks.append(row)
                atomic(FOLDER/f'primary_{area}_{label}_{o}.npz',blocks=f.blocks,columns=np.asarray(f.names),
                       values=f.values,scores=f.scores,direct=f.direct,learned=f.learned)
    prim=pd.DataFrame(checks)
    prim[['adjusted_pred','adjusted_residual']]=holm(prim[['pred_p','remaining_p']].values.ravel()).reshape(-1,2)
    print(prim.round(7).to_string(index=False))
    print(pd.DataFrame(gains).round(7).to_string(index=False))
    for tag,result in [('projection',rows),('slices',contrasts),('primary',prim),
                       ('calibration',calibration),('risk',gains)]:
        pd.DataFrame(result).to_csv(OUT/('tomo_'+tag+'.csv'),index=False,float_format='%.12g')


if __name__=='__main__':
    main()
