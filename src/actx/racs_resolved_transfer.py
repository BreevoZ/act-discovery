"""Z98b. Paired spectral slopes and predictive transfer across resolution groups."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_resolved as r,racs_survivor_predict as q

b,p=r.b,q.p
MODELS=['mean','low','high','both','other','pool']
PAIRS=[('both','low'),('both','high'),('both','other'),('both','pool'),
       ('both','mean'),('other','mean'),('pool','mean')]


def align(h,c,ids):
    """A deletion in the other group can leave this sample unchanged."""
    out=np.repeat(c[:1],len(ids)+1,axis=0)
    pos=np.searchsorted(ids,h.groups)
    np.testing.assert_array_equal(ids[pos],h.groups)
    out[pos+1]=c[1:]
    return out


def envelopes(out,meta,pts,keys,primary=False):
    grid=[]
    for (width,offset),(ids,v) in zip(b.s.GRID,pts,strict=True):
        n=len(ids)
        h=t.isf(.0125,n-1)
        se=v[1:].std(axis=0)*np.sqrt(n-1.)
        for col,lab in enumerate(keys):
            z=v[:,col]
            rec=dict(**meta,**lab,width=width,offset=offset,regions=n)
            grid.append(dict(**rec,value=z[0],se=se[col],low=z[0]-h*se[col],
                         high=z[0]+h*se[col],min_delete=z[1:].min(),max_delete=z[1:].max()))
            if primary and lab['focus']:
                out['delete'].extend(dict(**rec,region=g,value=y) for g,y in zip(ids,z[1:],strict=True))
    if primary:
        out['grid'].extend(row for row in grid if row['focus'])
    for j,key in enumerate(keys):
        tab=grid[j::len(keys)]
        u=tab[0]
        np.testing.assert_allclose([t0['value'] for t0 in tab],u['value'],atol=1.e-8)
        out['main'].append(dict(**meta,**key,value=u['value'],se=u['se'],
                max_se=max(t0['se'] for t0 in tab),minimum=min(t0['regions'] for t0 in tab),
                low=min(t0['low'] for t0 in tab),high=max(t0['high'] for t0 in tab),
                min_delete=min(t0['min_delete'] for t0 in tab),max_delete=max(t0['max_delete'] for t0 in tab)))


def slopes(out,w,z,target,case):
    a,y,names=r.sample(w,z,target,'ref24' if case=='ref24' else 'main')
    f=a.resolved.values
    index=[0] if target=='mask' or case!='main' else [0,1,2,3,4]
    y=y[:,index]
    flag=[f==i for i in [0,1]]
    for axis in ['low','high']:
        design=[p.designs(a[t],'north','main')[0][axis] for t in flag]
        points=[]
        for width,offset in b.s.GRID:
            region=b.s.s.region(a.ra.values,width,offset)
            ids=np.unique(region)
            fits=[]
            for sel,(x,cell) in zip(flag,design,strict=True):
                h=p.m.moments(x,y[sel],cell,region[sel])
                use=list(range(x.shape[1]))
                if case=='reduced':
                    use=[j for j in use if j not in [1,2,4]]
                val=h.solve(use)[:,0]
                fits.append(align(h,val,ids))
            if case=='main' and target=='survivor':
                expected={'low':-.957084,'high':-.774378}[axis]
                np.testing.assert_allclose(fits[0][0,0],expected,atol=1.e-6)
            estimates=np.column_stack([*fits,fits[1]-fits[0]])
            points.append((ids,estimates))
        key=[dict(group=group,model='slope',reference=axis,outcome=names[j],
              focus=int(case=='main' and group=='difference' and target=='survivor' and j==0))
              for group in ['unresolved','resolved','difference'] for j in index]
        meta=dict(test='slope',target=target,case=case,n0=flag[0].sum(),n1=flag[1].sum())
        envelopes(out,meta,points,key,case=='main' and target=='survivor')


def fit(x,y,penalty):
    ridge=np.eye(x.shape[1])*penalty
    ridge[0,0]=0.
    return np.linalg.solve(x.T@x+ridge,x.T@y)


def predict(x,y,cols,fold,flag,penalty):
    """Keep test directions out of same-group, opposite-group and pooled training."""
    out=np.full((6,*y.shape),np.nan)
    for j in np.unique(fold):
        val=fold==j
        for i in [0,1]:
            train=(~val)&(flag==i)
            test=val&(flag==i)
            other=val&(flag!=i)
            if train.sum()<=len(cols[-1]):
                raise ValueError('training support')
            for k,h in enumerate(cols):
                a=x[:,h]
                beta=fit(a[train],y[train],penalty)
                out[k,test]=a[test]@beta
                if k==3:
                    out[4,other]=a[other]@beta
        h=cols[-1]
        u=x[:,h]
        out[5,val]=u[val]@fit(u[~val],y[~val],penalty)
    if not np.isfinite(out).all():
        raise ValueError('missing predictions')
    return out


def gains(pred,y,flag):
    error=(pred-y)**2
    group=[flag==0,flag==1,np.ones(len(y),bool)]
    risk=np.stack([error[:,i].mean(axis=1) for i in group])
    return np.stack([risk[:,MODELS.index(base)]-risk[:,MODELS.index(model)]
                     for model,base in PAIRS],axis=1).ravel()


def forecast(out,w,z,case):
    a,y,names=r.sample(w,z,'survivor','main')
    outcomes=names[:3]
    y=y[:,:3]
    x,cols,fold,penalty=q.features(a,'north',case)
    flag=a.resolved.values
    meta=dict(test='error',target='survivor',case=case,n0=(flag==0).sum(),n1=(flag==1).sum())
    pred=predict(x,y,cols,fold,flag,penalty)
    np.testing.assert_allclose(pred[:,:,0],pred[:,:,1]-pred[:,:,2],atol=1.e-9)
    for f in [0,1]:
        keep=flag==f
        direct=q.direct(x[keep],y[keep],cols,penalty,fold[keep])
        np.testing.assert_allclose(pred[:4,keep],direct,atol=1.e-9)
    groupnames=['unresolved','resolved','pooled']
    for f,g in enumerate(groupnames):
        for j in [-1,*np.unique(fold)]:
            mask=((flag==f)|(f==2))&((fold==j)|(j==-1))
            if not mask.any():
                continue
            for h,label in enumerate(MODELS):
                err=y[mask,0]-pred[h,mask,0]
                out['risk'].append(dict(**meta,group=g,fold=j,model=label,n=mask.sum(),
                    mse=(err**2).mean(),bias=err.mean(),mae=abs(err).mean()))
    point=gains(pred,y,flag)
    points=[]
    cache={}
    for width,offset in b.s.GRID:
        region=b.s.s.region(a.ra.values,width,offset)
        ids=np.unique(region)
        values=[point]
        for g in ids:
            use=region!=g
            code=use.tobytes()
            if code not in cache:
                pred=predict(x[use],y[use],cols,fold[use],flag[use],penalty)
                cache[code]=gains(pred,y[use],flag[use])
            values.append(cache[code])
        points.append((ids,np.stack(values)))
    key=[dict(group=g,model=model,reference=base,outcome=name,
         focus=int(g=='resolved' and base in ['low','high'] and name=='y4' and case=='main'))
         for g in groupnames for model,base in PAIRS for name in outcomes]
    envelopes(out,meta,points,key,case=='main')


def run():
    w,z,_,_=r.d.collect()
    out={h:[] for h in ['main','grid','delete','risk']}
    for target in ['mask','survivor']:
        for case in ['main','reduced']+(['ref24'] if target=='survivor' else []):
            slopes(out,w,z,target,case)
        print(target,'slopes complete',flush=True)
    for case in ['main','contiguous','linear']:
        forecast(out,w,z,case)
        print(case,'predictions complete',flush=True)
    for name,rows in out.items():
        r.d.write('transfer_'+name,rows)
    print(pd.DataFrame(out['main']).query('focus==1').to_string(index=False))


if __name__=='__main__':
    run()
