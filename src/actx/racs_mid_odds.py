"""Z102. Exact conditional likelihood and the origin of an absolute contrast."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import gammaln
from scipy.stats import t
from . import racs_mid_replication as r

d,c,s=r.d,r.c,r.s
CASES=['main','fine','coarse','first','shape','change','location','bright','faint','mid_compact','all_codes']
NAMES=['joint','steep','flat','interaction']


def logchoose(n,k):
    return gammaln(n+1.)-gammaln(k+1.)-gammaln(n-k+1.)


@dataclass
class Distribution:
    start: np.ndarray
    base: np.ndarray
    k: np.ndarray
    label: np.ndarray

    def expectation(self,theta):
        a=self.base+self.k*theta
        p=np.exp(a-np.maximum.reduceat(a,self.start)[self.label])
        return np.add.reduceat(self.k*p,self.start)/np.add.reduceat(p,self.start)


def distribution(a,b,m):
    """Counts a, b in flag 0, 1 and m total central hits."""
    first=np.maximum(m-a,0)
    last=np.minimum(m,b)
    length=last-first+1
    if (np.any(a<1) or np.any(b<1) or np.any(length<=0) or np.any(m<0) or np.any(m>a+b)):
        raise ValueError('invalid margins')
    start=np.cumsum(length)-length
    label=np.repeat(np.arange(len(length)),length)
    k=first[label]+np.arange(length.sum())-start[label]
    base=logchoose(b[label],k)+logchoose(a[label],m[label]-k)
    return Distribution(start,base,k,label)


def table(code,z,y,flat):
    if not np.isin(y,[0.,1.]).all() or not np.isin(z,[0,1]).all():
        raise ValueError('central binary variables required')
    def count(a):
        return np.bincount(code,a).astype(np.int64)
    n=count(np.ones(len(z)))
    n1=count(z)
    mask=(n>n1)&(n1>0)
    bands=count(flat)
    if np.any((bands!=0)&(bands!=n)):
        raise ValueError('cell includes two bands')
    return [x[mask] for x in [n-n1,n1,count(y),count(z*y),bands>0]]


def fit(a,b,m,k):
    """Within mixed cells allow degenerate outcome margins. These still have weight."""
    if not len(k):
        raise ArithmeticError('no joint support')
    dist=distribution(a,b,m)
    lo=np.maximum(m-a,0)
    hi=np.minimum(b,m)
    if np.any(k<lo) or np.any(k>hi):
        raise ArithmeticError('impossible observation')
    if not lo.sum()<k.sum()<hi.sum():
        raise ArithmeticError('unbounded log odds')
    n=a+b
    mass=(a*b/n).sum()
    zero=(b*m/n).sum()
    theta=brentq(lambda w:dist.expectation(w).sum()-k.sum(),-36.,36.,xtol=1.e-11)
    mh=np.log(np.sum(k*(a-m+k)/n)/np.sum((b-k)*(m-k)/n))
    observed=100.*(k.sum()-zero)/mass
    def project(t):
        return 100.*(dist.expectation(t).sum()-zero)/mass
    result=dict(log_or=theta,mantel=mh,observed=observed)
    audit=dict(cells=len(a),variable=(lo<hi).sum(),mass=mass,hit0=(m-k).sum(),
               hit1=k.sum(),n0=a.sum(),n1=b.sum(),expected0=zero)
    return result,project,audit


def one(code,z,y,flat,full=False):
    a,b,m,k,positive=table(code,z,y,flat)
    sets=[np.ones(len(a),bool),~positive,positive]
    result=[]
    predict=[]
    audits=[]
    for use in sets:
        vals,g,stats=fit(a[use],b[use],m[use],k[use])
        result.append(vals)
        predict.append(g)
        audits.append(stats)
    for i,(val,g) in enumerate(zip(result,predict,strict=True)):
        val['common']=g(result[0]['log_or'])
        val['from_steep']=g(result[1]['log_or'])
        val['from_flat']=g(result[2]['log_or'])
        val['residual']=val['observed']-val['common']
        val['less_steep']=val['observed']-val['from_steep']
        val['less_flat']=val['observed']-val['from_flat']
    keys=list(result[0])
    out=np.array([list(v.values()) for v in result])
    out=np.vstack([out,out[2]-out[1]])
    if full:
        w,_=r.weights(z,np.where(flat,0.,-1.),code)
        np.testing.assert_allclose(out[:,2],100.*(w@y),atol=1.e-9)
        np.testing.assert_allclose(out[0,2],out[0,3],atol=1.e-8)
        np.testing.assert_allclose([out[1,2],out[2,2]],[out[1,4],out[2,5]],atol=1.e-8)
    return out,keys,audits


def reports(out,meta,runs,keys,groups,main):
    rows=[]
    for width,phase,ids,tbl in runs:
        critical=t.isf(.0125,len(ids)-1)
        se=tbl[1:].std(axis=0)*np.sqrt(len(ids)-1)
        for i,group in enumerate(groups):
            for j,key in enumerate(keys):
                value=tbl[0,i,j]
                error=se[i,j]
                row=dict(**meta,group=group,term=key,width=width,phase=phase,regions=len(ids),
                     primary=int(main and group=='interaction' and key=='log_or'),
                     value=value,se=error,low=value-critical*error,high=value+critical*error,
                     min_delete=tbl[1:,i,j].min(),max_delete=tbl[1:,i,j].max())
                rows.append(row)
                if meta['case']=='main' and group=='interaction' and key in ['log_or','residual','difference']:
                    out['delete'].extend(dict(**meta,group=group,term=key,width=width,phase=phase,
                         region=reg,value=v) for reg,v in zip(ids,tbl[1:,i,j],strict=True))
    if meta['case'] in ['main','prior']:
        out['grid'].extend(rows)
    for (group,key),df in pd.DataFrame(rows).groupby(['group','term'],sort=False):
        q=df.iloc[0]
        entry=dict(**meta,group=group,term=key,primary=q.primary,minimum=df.regions.min(),
                   value=q.value,se=q.se,max_se=df.se.max(),low=df.low.min(),high=df.high.max(),
                   min_delete=df.min_delete.min(),max_delete=df.max_delete.max())
        if key in ['log_or','mantel']:
            entry.update(ratio=np.exp(q.value),lower=np.exp(df.low.min()),upper=np.exp(df.high.max()))
        out['main'].append(entry)


def spatial(ra,point,callback):
    cache={}
    runs=[]
    for width,phase in s.GRID:
        region=s.s.region(ra,width,phase)
        ids=np.unique(region)
        trial=[point]
        for j in ids:
            keep=region!=j
            token=keep.tobytes()
            if token not in cache:
                cache[token]=callback(keep)
            trial.append(cache[token])
        runs.append((width,phase,ids,np.stack(trial)))
    return runs


def analyze(out,a,area,case):
    v,flux,index,code=r.comparison(a,case)
    y=v.site_on.values
    z=v.resolved.values
    flat=index>=-.5
    meta=dict(area=area,case=case,n=len(v))
    point,keys,audits=one(code,z,y,flat,True)
    for name,rec in zip(NAMES[:3],audits,strict=True):
        out['margins'].append(dict(**meta,group=name,**rec))
    runs=spatial(v.ra.values,point,lambda k:one(code[k],z[k],y[k],flat[k])[0])
    reports(out,meta,runs,keys,NAMES,case=='main' and area in ['south','spt'])
    print(area,case,np.exp(point[:,0]),point[-1,2:4],flush=True)


def common(out,w):
    a=d.area_table(w,'south')
    h=a[a.spt]
    v,_,index,code=r.comparison(h,'main')
    z=v.resolved.values
    act=v.act_site_on.values
    spt=v.spt_sync_on.values
    joint=act*spt
    outcomes=dict(act=act,spt=spt,both=joint,only_act=act-joint,only_spt=spt-joint,
                  neither=1.-act-spt+joint,difference=act-spt,act_pair=v.act_site.values,
                  spt_pair=v.spt_sync.values,paired_difference=v.act_site.values-v.spt_sync.values)
    y=np.column_stack(list(outcomes.values()))*100.
    for j,x in enumerate([np.ones(len(v),bool),index<-.5,index>=-.5]):
        for flag in [0,1]:
            t=x&(z==flag)
            out['shared'].append(dict(group=NAMES[j],flag=flag,n=t.sum(),
                              **{key:value[t].sum() for key,value in outcomes.items()}))
    def trial(k):
        mat,_=r.weights(z[k],index[k],code[k])
        return mat@y[k]
    point=trial(np.ones(len(v),bool))
    runs=spatial(v.ra.values,point,trial)
    for _,_,_,t0 in runs:
        np.testing.assert_allclose(t0[:,:,0],t0[:,:,2]+t0[:,:,3],atol=1.e-9)
        np.testing.assert_allclose(t0[:,:,1],t0[:,:,2]+t0[:,:,4],atol=1.e-9)
        np.testing.assert_allclose(t0[:,:,5],-t0[:,:,2:5].sum(axis=2),atol=1.e-9)
    reports(out,dict(area='shared',case='main',n=len(v)),runs,list(outcomes),NAMES,False)


def run():
    w,_=d.collect()
    out={k:[] for k in ['main','grid','delete','margins','shared']}
    for area in d.AREAS:
        a=d.area_table(w,area)
        for case in CASES+(['prior','matched','nvss'] if area=='north' else []):
            analyze(out,a,area,case)
    common(out,w)
    for key,records in out.items():
        d.write('odds_'+key,records)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
