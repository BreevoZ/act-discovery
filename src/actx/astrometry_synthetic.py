"""Synthetic position quantization on the observed declination distribution."""
import numpy as np
import pandas as pd
from . import astrometry_stats as m

p=m.p
SEED=293042
N=160000


def render(lat,sigma,method,rng,dual=True):
    """Two noisy localizations of one object and an independent X-ray position."""
    n=len(lat)
    dec=lat+rng.uniform(0.,1./120.,n)
    ra=rng.uniform(0.,360.,n)
    def displaced(err):
        u,v=rng.normal(size=(2,n))
        return p.geo.destination(ra,dec,np.hypot(u,v)*err/60.,np.arctan2(v,u))
    u,v=displaced(4.)
    a,d=np.stack([displaced(sigma),displaced(sigma)],axis=-1)
    # Translate each longitude near the source before choosing a grid point.
    x=(21600.-120.*ra)[:,None]-120.*((a-ra[:,None]+180.)%360.-180.)
    y=7560.+120.*d
    if method in ['floor','round']:
        fn=np.floor if method=='floor' else np.rint
        x,y=fn(x),fn(y)
        dx=abs(x[:,0]-x[:,1])
        dy=abs(y[:,0]-y[:,1])
        label=np.where((dx==0)&(dy==0),0,np.where((dx==1)&(dy==0),1,np.where((dy==1)&(dx==0),2,3)))
    elif method=='continuous':
        label=np.zeros(n,int)
    else:
        raise ValueError('centering')
    if not dual:
        x,y=x[:,:1],y[:,:1]
        label=np.zeros(n,int)
    return x.mean(axis=1),y.mean(axis=1),u,v,label


def independent(lat,rng):
    """No axis-related signal. Assign the orientation independently of the jitter."""
    n=len(lat)
    x=rng.integers(0,43200,size=n).astype(float)
    y=np.rint(7560.+lat*120.)
    group=rng.choice([0,1,2],n,p=[.6,.2,.2])
    x[group==1]+=.5
    y[group==2]+=.5
    a,d=p.c.x.coordinates(y+.5,x+.5)
    u,v=rng.normal(size=(2,n))
    r,s=p.geo.destination(a,d,np.hypot(u,v)*10./60.,np.arctan2(v,u))
    return x,y,r,s,group


def compute(data,shift,radius):
    x,y,u,v,group=data
    n=len(x)
    a,d=p.c.x.coordinates(y+shift,x+shift)
    w=60.*p.geo.vector(a,d,u,v)
    z=dict(center=np.arange(n),slot=np.zeros(n,int),cts=np.ones(n),west=w.real,north=w.imag)
    q=m.moments(z,n,radius)
    ok=group<=2
    idx=np.floor((y-7560.)/1200.)
    _,j=np.unique(idx[ok],return_inverse=True)
    k=group[ok]*len(np.unique(j))+j
    acc=np.column_stack([np.bincount(k,weights=row[ok],minlength=3*(j.max()+1)) for row in q.T])
    b=acc.reshape(3,-1,acc.shape[-1])
    b=b[:,b[0,:,0]>0]
    pooled=m.scale(q[ok].sum(axis=0))
    out=dict(generated=n,retained=b[:,:,0].sum(),hits=b[:,:,1].sum(),mw=pooled[5],mn=pooled[6],
             single=b[0,:,0].sum(),h=b[1,:,0].sum(),v=b[2,:,0].sum())
    if np.min(b[:,:,3].sum(axis=1))>0:
        _,theta=m.estimate(b)
        out.update(narrow=theta[2],centered=theta[4],total_gain=theta[7])
    return out


def run():
    t,_=p.sample()
    k=(t['mask']=='S')&t.group.isin(p.c.AXES)
    lat=np.floor(t.loc[k].dec.values*120.)/120.
    rng=np.random.default_rng(SEED)
    rows=[]
    for sigma in [3.,6.,10.,14.]:
        s=rng.choice(lat,N)
        for method in ['round','floor','continuous','independent']:
            if method=='independent' and sigma!=3.:
                continue
            sim=independent(s,rng) if method=='independent' else render(s,sigma,method,rng)
            for shift in [0.,.5]:
                for radius in [20.,40.,60.]:
                    info=compute(sim,shift,radius)
                    if 'narrow' not in info:
                        info.update(narrow=np.nan,centered=np.nan,total_gain=np.nan)
                    rows.append(dict(method=method,sigma=10. if method=='independent' else sigma,
                                     shift=shift,radius=radius,**info))
    z=pd.DataFrame(rows)
    p.write('synthetic',z)
    print(z[(z.radius==40)&(z.sigma.isin([6.,10.]))].to_string(index=False))


if __name__=='__main__':
    run()
