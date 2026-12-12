"""W2. Two redshift intervals about identical anchors, with both table margins fixed."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .conditional_data import FOLDER,OUT,TRACERS,NEW,population,spectra
from .conditional_counts import ANGLES,U,angular,weighted,atomic,optical
from .conditional_analysis import design,window,BASE,RINGS,fieller,holm,covariance


def anchors(z):
    return (np.rint(z*10000).astype(int)//200*2+1)/100.


def count(q,c,t):
    z=anchors(q.z.values)
    images=angular(q.assign(z=z),c,weighted(c,['main','raw']))
    for j,name in enumerate(['main','raw']):
        atomic(FOLDER/f'{t}_margin_{name}.npz',ids=q.id.values,angles=ANGLES,cuts=U,center=z,
               region=q.region.values,counts=images[...,j])


def load(a,t,name='main'):
    with np.load(FOLDER/f'{t}_margin_{name}.npz') as f:
        np.testing.assert_equal(f['angles'],ANGLES)
        np.testing.assert_equal(f['cuts'],U)
        idx=pd.Index(a.id).get_indexer(f['ids'])
        assert (idx>=0).all()
        q=a.iloc[idx].reset_index(drop=True).assign(region=f['region'])
        np.testing.assert_equal(f['center'],anchors(q.z.values))
        return q,f['counts']


def interval_counts(x,ring,u=BASE):
    j=window(np.r_[0.,ANGLES],*RINGS[ring])
    cuts=np.r_[0.,U,np.inf]
    a,b,c,d=u
    h=x[:,j].sum(axis=(1,3))
    return h[:,window(cuts,a,b)].sum(axis=1),h[:,window(cuts,c,d)].sum(axis=1)


def statistic(a,r,i,j):
    x=a+r
    n=x[i]+x[j]
    inv=np.divide(1.,n,out=np.zeros(len(n)),where=n>0.)
    p=(a[i]+a[j])*inv
    # Use both pooled proportions directly to avoid cancellation when the remote count is zero.
    b=(r[i]+r[j])*inv
    d=(a[i]*r[j]-r[i]*a[j])*inv
    v=x[i]*x[j]*p*b*inv
    return d,v


def ratio_fit(d,y):
    f=d.evaluate_pairs(y)
    rows=[]
    influence={}
    g=len(f.block)
    for h in range(0,len(f.names),2):
        m,e=f.mean[h:h+2]
        if not e>0.:
            continue
        se=f.se[h]
        stat=m/se
        t=m/e
        H=(f.scores[:,h]-t*f.scores[:,h+1])/e
        kind,l,r=fieller(m,e,f.cov[h:h+2,h:h+2],g)
        key=f.names[h]
        rows.append(dict(key=key,value=m,se=se,t=stat,p=student.cdf(stat,g-1),exposure=e,
            exposure_se=f.se[h+1],norm=t,norm_se=np.sqrt(covariance(H)),kind=kind,lo=l,hi=r,
            active=d.u@(y.iloc[:,h+1].values>0.),blocks=g))
        influence[key]=H
    return pd.DataFrame(rows).set_index('key'),pd.DataFrame(influence,index=d.blocks)


def measure(q,x,d,names):
    z=anchors(q.z.values)
    np.testing.assert_equal(z[d.i],z[d.j])
    y={}
    for key,(r,u) in names.items():
        a,b=interval_counts(x,r,u)
        y[key],y[key+'_information']=statistic(a,b,d.i,d.j)
    return ratio_fit(d,pd.DataFrame(y))


def comparison(f,h,x,y):
    r=f.loc[x,'norm']-f.loc[y,'norm']
    s=(h[x]-h[y]).values
    se=np.sqrt(covariance(s))
    return dict(first=x,second=y,gap=r,gap_se=se,t=r/se,blocks=len(s),
                correlation=covariance(np.column_stack([h[x],h[y]]))[0,1]/(f.loc[x,'norm_se']*f.loc[y,'norm_se']))


def main():
    start=monotonic()
    a=optical()
    rows=[]
    edges=[]
    scores=[]
    terms={label:(label,BASE) for label in ['inner','outer','first','second','field','far']}
    for t in TRACERS:
        q,c=population(a,t,spectra(t))
        count(q,c,t)
        del c
        d=design(q,retain=True)
        for name in ['main','raw']:
            tab,x=load(a,t,name)
            np.testing.assert_equal(tab.id.values,q.id.values)
            f,h=measure(q,x,d,terms if name=='main' else {'field':terms['field'],'far':terms['far']})
            rows.append(f.reset_index().assign(survey=t,weight=name))
            edges.append(dict(survey=t,weight=name,**comparison(f,h,'field','far')))
            if name=='main':
                scores.append(h.rename_axis('block').reset_index().assign(survey=t))
            del x
        print(t,round(monotonic()-start,1),flush=True)
        del d,q
    res=pd.concat(rows,ignore_index=True)
    k=(res.key=='field')&(res.weight=='main')&res.survey.isin(NEW)
    assert k.sum()==4
    res['holm_4']=np.nan
    res.loc[k,'holm_4']=holm(res.loc[k,'p'].values)
    print(res[res.key=='field'][['survey','weight','norm','norm_se','t','p','holm_4','active']].to_string(index=False))
    for key,w in [('margin',res),('interaction',edges),('margin_scores',pd.concat(scores,ignore_index=True))]:
        pd.DataFrame(w).to_csv(OUT/f'conditional_{key}.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
