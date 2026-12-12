"""W3c. Geographic leverage and finite-sample errors for the selected scale differences."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .edge_estimate import fields,estimate,SETS,OUT
from .edge_project import contrast,BANDS
from .edge_profile import groups,vector,shape,covariance
from .ucenter_data import setup,tiles
from .tracer_pair import optical

KEYS={'desi':('small','middle'),'eboss':('small','far')}


def ratio(Y):
    a,c,b=np.moveaxis(Y,-1,0)
    return np.divide(c,np.sqrt((a*b).clip(min=0.)),out=np.full_like(a,np.nan),where=(a>0)&(b>0))


def inspect(a,tag):
    q,c,z=setup(a,tag)
    local=tiles(q,c,z)
    cap=[t.groupby('region').north.mean() for t in c]
    rows=[]
    for t in local:
        k=np.stack([np.diff(p.indptr) for p in t.sky],axis=1)
        both=(k>=10).all(axis=1)
        either=(k>=10).any(axis=1)
        def check(i):
            return np.mean((k[:,i]>=10.)&~both)
        rows.append(dict(block=t.block,north=cap[0].loc[t.block],other_north=cap[1].loc[t.block],
                         sky=len(k),both=both.mean(),either=either.mean(),J=both.sum()/max(1,either.sum()),
                         red_only=check(0),elg_only=check(1),red=len(t.X['balanced'][0]),elg=len(t.X['balanced'][1]),
                         mean_min=np.minimum(*k.T).mean(),dense=(k>=40).all(axis=1).mean()))
    return pd.DataFrame(rows).set_index('block')


def data(f,tag,j=0):
    names=KEYS[tag]
    V=[]
    for label in names:
        y,_,valid,_=estimate(f,'main',contrast(*BANDS[label]),j)
        assert valid.all()
        V.append(y)
    return np.stack(V,axis=1)


def diff(v,n):
    o=[]
    w=n/n.sum()
    for y in np.moveaxis(v,1,0):
        o.append(shape(*vector(y,w))['rho'])
    m=o[0][0]-o[1][0]
    h=o[0][1]-o[1][1]
    se=np.sqrt(covariance(h))
    return dict(n=n.sum(),groups=len(n),first=o[0][0],second=o[1][0],gap=m,se=se,t=m/se,
                p=2.*student.sf(abs(m/se),len(n)-1),max_weight=w.max()),h


def samples(cover):
    yield 'all',np.ones(len(cover),bool)
    yield 'north',cover.north.values>.5
    yield 'south',cover.north.values<=.5
    for k in ['both','J','dense','mean_min','red_only','elg_only']:
        a=cover[k].values
        high=a>np.median(a)
        yield k+'_low',~high
        yield k+'_high',high
    yield 'common',cover.both.values>.65
    yield 'overlap',cover.J.values>.75


def bootstrap(v,n,seed):
    g=len(n)
    rng=np.random.default_rng(seed)
    w=n/n.sum()
    b=16384
    vals=[]
    for _ in range(b//512):
        p=rng.multinomial(g,np.full(g,1./g),size=512)
        totals=((p*w)@v.reshape(g,-1)).reshape(-1,2,3)
        r=ratio(totals)
        vals.append(r[:,0]-r[:,1])
    a=np.concatenate(vals)
    low,mid,high=np.nanpercentile(a,[2.5,50.,97.5])
    q=(np.einsum('i,ijk->jk',w,v)-w[:,None,None]*v)
    u=ratio(q)
    loo=u[:,0]-u[:,1]
    return dict(reps=b,invalid=np.isnan(a).sum(),median=mid,low=low,high=high,sd=np.nanstd(a,ddof=1),
              worst=np.nanmin(loo),best=np.nanmax(loo),jackknife=np.nanstd(loo)*(g-1.)**.5),loo


def main():
    start=monotonic()
    a=optical()
    slices=[]
    cover=[]
    boots=[]
    broader=[]
    for i,tag in enumerate(SETS):
        s=fields(tag)
        h=inspect(a,tag).loc[s['block']].copy()
        n=s['n']
        h['n']=n
        for j,weight in enumerate(['main','raw']):
            v=data(s,tag,j)
            for label,ok in samples(h):
                if ok.sum()<12:
                    continue
                try:
                    row,_=diff(v[ok],n[ok])
                except ValueError:
                    slices.append(dict(survey=tag,weight=weight,case=label,supported=False))
                    continue
                slices.append(dict(survey=tag,weight=weight,case=label,supported=True,**row))
            row,d=diff(v,n)
            h[weight+'_score']=d
            extra,loo=bootstrap(v,n,6110+i)
            h[weight+'_omitted']=loo
            boots.append(dict(survey=tag,weight=weight,**row,**extra))
            for grouping,H in groups(d[:,None],s['block']):
                se=np.sqrt(covariance(H)[0,0])
                t=row['gap']/se
                broader.append(dict(survey=tag,weight=weight,**grouping,groups=len(H),t=t,se=se,
                            p=2.*student.sf(abs(t),len(H)-1)))
        cover.append(h.reset_index().assign(survey=tag))
        print(tag,round(monotonic()-start,2),flush=True)
    for label,f in dict(coverage=pd.concat(cover),samples=pd.DataFrame(slices),bootstrap=pd.DataFrame(boots),
                        errors=pd.DataFrame(broader)).items():
        f.to_csv(OUT/f'pairgraph_{label}.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
