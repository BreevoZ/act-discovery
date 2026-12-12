"""Z1. Fixed signed temperature associations with cluster uncertainty and sky diagnostics."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .edge_profile import groups,covariance,holm
from .velocity_data import PIVOT,OUT,sample
from .velocity_aperture import read,RADII,COLUMNS
from .velocity_proxy import load,COLUMNS as PROXIES

DRAWS=65536
PRIMARY=RADII.tolist().index(2.1)


def moments(total,n):
    nt=n.sum()
    value=total.sum(axis=0)/nt
    s=total/nt-(n/nt)[:,None]*value
    V=covariance(s)
    return value,s,V


def summarize(n,v,key):
    y,s,C=moments(v,n)
    e=np.sqrt(C.diagonal())
    stat=y/e
    p=2.*student.sf(abs(stat),len(n)-1)
    for m in range(len(y)):
        yield dict(**key[m],n=n.sum(),groups=len(n),value=y[m],se=e[m],
                   t=stat[m],p=p[m],excess=student.sf(stat[m],len(n)-1))


def resample(n,total,s,mean,seed,draws=DRAWS):
    rng=np.random.default_rng(seed)
    boot=[]
    signs=[]
    b=len(n)
    sd=covariance(s)
    for start in range(0,draws,1024):
        count=min(1024,draws-start)
        k=rng.integers(0,b,(count,b))
        boot.append(total[k].sum(axis=1)/n[k].sum(axis=1))
        z=2.*rng.integers(0,2,(count,b),dtype=np.int8)-1.
        signs.append(z@s)
    a=np.concatenate(boot)
    v=np.concatenate(signs)
    deleted=mean-s/(1.-n/n.sum())
    return dict(draws=draws,lower=np.quantile(a,.025),upper=np.quantile(a,.975),boot_sd=a.std(ddof=1),
            delete_min=deleted.min(),delete_max=deleted.max(),max_share=n.max()/n.sum(),
            leverage=abs(s).max()/np.sqrt(sd),sign_p=(1+(v>=mean).sum())/(len(v)+1))


def stats(tag,seed):
    d=sample(tag)
    plate=read(tag,d)
    h=load(tag,d)
    block=h['block']
    order=d.groupby('block').indices
    n=h['n']
    q=h['score']
    # [regions,proxy,radius,channel]. Order is fixed for all tests.
    tab=np.zeros((len(n),len(PROXIES),len(RADII),len(COLUMNS)))
    for k,b in enumerate(block):
        ids=order[b]
        assert len(ids)==n[k]
        X=plate[ids].reshape(len(ids),-1)
        tab[k]=(q[ids].T@X).reshape(tab.shape[1:])
    labels=[dict(survey=tag,proxy=k,radius=r,map=sky)
            for k in PROXIES for r in RADII for sky in COLUMNS]
    packed=tab.reshape(len(n),-1)
    for v in summarize(n,packed,labels):
        yield 'aperture',v
    y,S,V=moments(packed,n)
    np.testing.assert_allclose(S.sum(axis=0),0.,atol=1.e-12)
    K=np.arange(len(RADII)*len(COLUMNS)).reshape(len(RADII),len(COLUMNS))
    primary=K[PRIMARY,0]
    main=y[primary]
    s=S[:,primary]
    for j,item in enumerate(labels):
        if item['proxy']=='primary' or (item['map']=='tsznull' and item['radius']==2.1):
            comparable=item['map']=='tsznull'
            delta=main-y[j] if comparable else np.nan
            se=np.sqrt(covariance(s-S[:,j])) if comparable else np.nan
            yield 'pairing',dict(**item,difference=delta,se=se,
                 t=delta/se if se>0. else np.nan,r=V[primary,j]/np.sqrt(V[primary,primary]*V[j,j]))
    for i,b in enumerate(block):
        yield 'regions',dict(survey=tag,block=b,n=n[i],total=packed[i,primary],score=s[i],
                             **{k:S[i,j] for k,j in zip(COLUMNS,K[PRIMARY])})
    for i,key in enumerate(COLUMNS):
        idx=K[PRIMARY,i]
        for label,Q in groups(S[:,idx,None],block):
            se=np.sqrt(covariance(Q)[0,0])
            yield 'groups',dict(survey=tag,map=key,**label,groups=len(Q),value=y[idx],
                                se=se,t=y[idx]/se,p=2.*student.sf(abs(y[idx]/se),len(Q)-1),
                                excess=student.sf(y[idx]/se,len(Q)-1))
    yield 'resample',dict(survey=tag,**resample(n,packed[:,primary],s,main,seed))
    for i,r in enumerate(RADII):
        for j,v in enumerate(RADII):
            yield 'covariance',dict(survey=tag,first=r,second=v,value=V[K[i,0],K[j,0]])


def main():
    rows={}
    for seed,tag in enumerate(PIVOT):
        for name,r in stats(tag,seed+18942):
            rows.setdefault(name,[]).append(r)
    a={k:pd.DataFrame(v) for k,v in rows.items()}
    f=a['aperture']
    t=f[(f.radius==2.1)&(f.proxy=='primary')&(f['map']=='tsznull')].copy()
    assert len(t)==3
    t['holm']=holm(t.excess.values)
    a['primary']=t
    for key,g in a.items():
        g.to_csv(OUT/f'velocity_{key}.csv',index=False,float_format='%.12g')
    print('Primary')
    print(t.to_string(index=False))
    print('Aperture comparison')
    print(f[(f.proxy=='primary')&((f['map']=='tsznull')|(f.radius==2.1))][
        ['survey','map','radius','value','se','t']].round(6).to_string(index=False))
    print(a['resample'].round(6).to_string(index=False))


if __name__=='__main__':
    main()

