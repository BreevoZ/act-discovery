"""Z29. Test the nested moment identity and deviations from conditional independence."""
import numpy as np
import pandas as pd
from . import radius_layers as l
from .compact import write_csv

SEED=20262901
TOTAL=65536
COUNT=[(4,0,1),(5,4,6),(20,3,37)]
LAWS=['uniform','tilted','clustered']


def example(rng,counts,law,samples):
    if law not in LAWS:
        raise ValueError('law')
    length=l.widths(rng.uniform(1130.,2350.,samples))
    t=np.zeros((samples,3,9))
    lists=[]
    edge=np.zeros((samples,1))
    direct=[]
    for k,size in enumerate(counts):
        x=rng.random((samples,size))
        if law=='tilted':
            tilt=[-3.,.5,4.][k]
            x=np.log1p(np.expm1(tilt)*x)/tilt
        if law=='clustered':
            center=rng.random((samples,1))
            q=(center+.045*rng.normal(size=x.shape))%1.
            x=np.where(rng.random(x.shape)<.7,q,x)
        mean=x.sum(axis=1,keepdims=True)/max(1,size)
        direct.append(np.column_stack([np.full(samples,size),x.sum(axis=1),
                                       ((x-mean)**2).sum(axis=1)]))
        lists.append(edge+length[:,k:k+1]*x)
        edge=edge+length[:,k:k+1]
        u=np.concatenate(lists,axis=1)/edge
        t[:,k,0]=u.shape[1]
        t[:,k,1]=u.mean(axis=1)
        t[:,k,3]=((u-u.mean(axis=1,keepdims=True))**2).sum(axis=1)
    nt=t[...,0].astype(int)
    mu,va=l.reference(nt,nt*t[...,1])
    score=(t[...,3]-mu)/np.sqrt(va)
    part,pred,n,s,ss=l.allocate(t,length,score)
    error=abs(np.stack(direct,axis=1)-np.stack([n,s,ss],axis=2)).max(axis=(0,1))
    if (error>1.e-10).any():
        raise ArithmeticError('direct layer validation')
    return part,pred,error


def moments(part,pred):
    p=part[:,:,0]
    w=part[:,:,1:].sum(axis=2)
    return np.stack([p,p*p,w,w*w,p*w,pred.sum(axis=2),w*w-pred.sum(axis=2),
                w*w-(part[:,:,1:]**2).sum(axis=2)],axis=2)


def run():
    rows=[]
    for i,counts in enumerate(COUNT):
        for j,law in enumerate(LAWS):
            seed=SEED+i*10+j
            rng=np.random.default_rng(seed)
            data=[]
            checks=[]
            for _ in range(TOTAL//2048):
                part,pred,error=example(rng,counts,law,2048)
                data.append(moments(part,pred))
                checks.append(error)
            a=np.concatenate(data)
            se=a.std(axis=0,ddof=1)/np.sqrt(len(a))
            avg=a.mean(axis=0)
            for k,radius in enumerate(l.RADII):
                for h,name in enumerate(['coarse','p2','within','w2','pw','predicted','gap','off_diagonal']):
                    v=avg[k,h]
                    uncertainty=se[k,h]
                    rows.append(dict(n8=counts[0],n12=counts[1],n16=counts[2],law=law,seed=seed,
                                samples=len(a),radius=radius,quantity=name,value=v,se=uncertainty,
                                stat=v/uncertainty if uncertainty>1.e-14 else np.nan,
                                max_error=np.max(checks)))
    df=pd.DataFrame(rows)
    null=df[df.law.ne('clustered')&df.quantity.isin(['within','pw','gap','off_diagonal'])]
    print('largest draw deviation',null.stat.abs().max(),'geometry',df.max_error.max())
    print(df[(df.law=='clustered')&(df.radius==16)&(df.quantity=='gap')][
              ['n8','n12','n16','value','se']].to_string(index=False))
    write_csv(l.r.c.OUT/'radius_layer_sim.csv',df)


if __name__=='__main__':
    run()
