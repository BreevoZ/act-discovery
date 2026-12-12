"""W3a. Conditional mark permutations, angular shifts and unequal coverage diagnostics."""
from time import monotonic
import numpy as np
import pandas as pd
from .conditional_analysis import design
from .conditional_counts import angular
from .tracer_pair import cells,domain,reweight,load,anchors,optical,SETS,CUTS,OUT
from .tracer_compare import select,effect


def permute(net,key,val,rng,repetitions=256):
    """Exact and Monte Carlo covariance when marks are jointly exchangeable in each stratum."""
    _,group=np.unique(key,axis=0,return_inverse=True)
    order=np.argsort(group,kind='stable')
    g=group[order]
    n=np.bincount(g)
    w=net[order]
    y=val[order]
    v=np.bincount(g,weights=w*w)
    np.testing.assert_allclose(np.bincount(g,weights=w),0.,atol=1.e-12)
    mean=np.column_stack([np.bincount(g,weights=t)/n for t in y.T])
    z=y-mean[g]
    C=z.T@((v/np.maximum(1,n-1))[g,None]*z)
    simulated=np.empty((repetitions,2))
    for i in range(repetitions):
        shuffle=np.argsort(g+rng.random(len(g)))
        simulated[i]=w@y[shuffle]
    return C,simulated


def shift(q,rng):
    """Random translation in longitude per cell. Keep all optical marks at fixed declination."""
    lat=(np.floor((q.dec.values+90.)/6.)+.5)*6.-90.
    nlon=np.maximum(1,np.rint(np.cos(np.deg2rad(lat))*60)).astype(int)
    unique,key=np.unique(q.region.values,return_inverse=True)
    dx=rng.choice([-1.,1.],size=len(unique))*rng.uniform(.25,.5,size=len(unique))
    a=q.ra.values*nlon/360.
    ra=(np.floor(a)+(a+dx[key])%1.)*360./nlon
    x=q.assign(ra=ra,z=anchors(q.z.values))
    np.testing.assert_equal(cells(x),q.region.values)
    return x


def shifted(q,c,w,b,rng):
    u=shift(q,rng)
    y=[]
    for d,v in zip(c,w):
        t=angular(u,d,v,angles=np.array([8.,30.]),cuts=CUTS)
        y.append(t[:,1,:, :,0].sum(axis=2)[:,[1,3]])
    x=np.zeros((len(q),4,2,2))
    x[:,2]=np.stack(y,axis=-1)
    # Apply the ordinary coverage cut to each new set of rings. Refit all weights.
    v,y,p=select(q,x,b)
    d=design(v)
    z=y[:,0]/y.sum(axis=1)
    f=d.evaluate(pd.DataFrame(z))
    gap=f.mean[0]-f.mean[1]
    se=np.sqrt(f.cov[0,0]+f.cov[1,1]-2.*f.cov[0,1])
    return dict(n=len(v),support=d.meta['support'],blocks=len(f.block),red=f.mean[0],
                elg=f.mean[1],gap=gap,se=se,t=gap/se)


def run():
    start=monotonic()
    a=optical()
    rows=[]
    nulls=[]
    for j,tag in enumerate(SETS):
        q,x,b=load(a,tag)
        v,y,p=select(q,x,b)
        val=y[:,0]/y.sum(axis=1)
        d=design(v,retain=True)
        r,s=effect(v,y,p,d)
        key=v.assign(z=anchors(v.z.values))[['region','Ngal','spec','z','source']].values
        C,sim=permute(d.net,key,val,np.random.default_rng(2319+j))
        diff=sim[:,0]-sim[:,1]
        sd=np.sqrt(np.array([1.,-1.])@C@np.array([1.,-1.]))
        rows.append(dict(survey=tag,observed=r['gap'],geographic_se=r['se'],exchangeable_se=sd,
                    simulated=len(sim),mean=diff.mean(),sd=diff.std(ddof=1),red=np.sqrt(C[0,0]),
                    elg=np.sqrt(C[1,1]),correlation=C[0,1]/np.sqrt(C[0,0]*C[1,1])))
        t,c,grid,z0=domain(a,tag)
        np.testing.assert_equal(t.id.values,q.id.values)
        _,w,_=reweight(c,grid,z0)
        rng=np.random.default_rng(77003+j)
        for i in range(32):
            z=shifted(q,c,w,b,rng)
            nulls.append(dict(survey=tag,trial=i,**z))
            if i%8==7:
                print(tag,i+1,round(monotonic()-start,2),flush=True)
    pd.DataFrame(rows).to_csv(OUT/'tracer_exchange.csv',index=False,float_format='%.12g')
    pd.DataFrame(nulls).to_csv(OUT/'tracer_shifts.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
