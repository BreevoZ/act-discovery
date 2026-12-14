"""Instrumental nulls for the ACT lattice phase diagnostic."""
from math import lcm
import numpy as np
import pandas as pd
from . import registration_phase as f,astrometry_synthetic as sim

m,p=f.m,f.p
SEED=38257
N=130000
PERIOD=np.arange(2,33)


def unrelated(lat,rng,err,method):
    """Place two positions independently inside adjacent assigned cells."""
    n=len(lat)
    a=30.
    x=rng.integers(0,43200,size=n)
    y=np.rint(7560.+120.*lat)
    # Either cell may supply the X-ray match. Other cells are invisible here.
    group=rng.choice([0,1,2],n,p=[.5,.25,.25])
    left=(group==1).astype(int)
    up=(group==2).astype(int)
    choose=rng.integers(0,2,n)
    if method=='uniform':
        u=rng.random(n)
        v=rng.random(n)
    elif method=='centered':
        u,v=(.5+rng.normal(size=(2,n))*6./a)%1.
    else:
        raise ValueError(method)
    ra,dec=p.c.x.coordinates(y+up*choose+v,x+left*choose+u)
    w,r=rng.normal(size=(2,n))
    a,b=p.geo.destination(ra,dec,err*np.hypot(w,r)/60.,np.arctan2(r,w))
    return x+.5*left,y+.5*up,a,b,group


def phase(data,shift=.5,half=60.):
    x,y,u,v,group=data
    use=group<=2
    a,b=p.c.x.coordinates(y+shift,x+shift)
    n=len(u)
    q=f.measure(u,v,a,b,np.arange(n),np.zeros(n,int),n,half)
    lat=np.floor((y-7560.)/1200.)
    _,j=np.unique(lat[use],return_inverse=True)
    idx=group[use]*(j.max()+1)+j
    x=np.column_stack([np.bincount(idx,weights=v[use],minlength=3*(j.max()+1)) for v in q.T])
    t=x.reshape(3,-1,q.shape[1])
    t=t[:,t[0,:,0]>0.]
    if np.any(t.sum(axis=1)[:,3]<=0.):
        raise ValueError('no group support')
    y,contrast=f.estimator(t)
    return dict(n=n,single=y[0,0],horizontal=y[1,0],vertical=y[2,0],hits=y[:3,3].sum(),
          cw_single=y[0,4],cn_single=y[0,5],cw_h=y[1,4],cn_h=y[1,5],
          cw_v=y[2,4],cn_v=y[2,5],effect=contrast[2],imag=contrast[3])


def simulate():
    tab,_=p.sample()
    lat=np.floor(tab.loc[(tab['mask']=='S')&tab.group.isin(p.c.AXES),'dec'].values*120.)/120.
    rng=np.random.default_rng(SEED)
    rows=[]
    for sigma in [3.,6.,10.,14.]:
        a=rng.choice(lat,N)
        for method in ['floor','round','uniform','centered']:
            if method in ['uniform','centered']:
                if sigma!=3.:
                    continue
                pos=unrelated(a,rng,4.,method)
                noise=0. if method=='uniform' else 6.
            else:
                pos=sim.render(a,sigma,method,rng)
                noise=sigma
            for radius in [30.,45.,60.]:
                rows.append(dict(method=method,sigma=noise,half=radius,**phase(pos,.5,radius)))
    return pd.DataFrame(rows)


def amplitudes(x,block,period=PERIOD,take=None):
    b,code=np.unique(block,return_inverse=True)
    amp=np.zeros((len(b),len(period)),complex)
    if take is not None:
        code,x=code[take],x[take]
    v=np.exp((2j*np.pi)*(x[:,None]%period)/period)
    np.add.at(amp,code,v)
    return amp


def null(amps,index,n=4999,period=PERIOD,seed=SEED+8):
    """Rotate every site of a block together by a random integral grid offset."""
    rng=np.random.default_rng(seed)
    stride=lcm(*[int(j) for j in period])
    out=[]
    for i in range(0,n,80):
        k=min(n-i,80)
        sign=rng.integers(0,stride,size=(k,amps.shape[0]),dtype=np.int64)
        z=np.empty((k,len(period)))
        for j,h in enumerate(period):
            unit=np.exp(2j*np.pi*np.arange(h)/h)
            z[:,j]=abs(unit[sign%h]@amps[:,j])/index[j]
        out.append(z)
    return np.concatenate(out)


def periodicity(n=4999):
    # Longitudinal and latitudinal phases use independent displacements.
    # Different samples have the same blocks and displacements per axis.
    t,_=p.c.components()
    t=t[t.group=='single']
    region=m.sky_blocks(t.ra.values,t.dec.values)
    rows=[]
    overall=np.zeros(n)
    for j,key in enumerate(['x','y']):
        x=t[key].values
        for kind in ['S','I']:
            take=t['mask'].values==kind
            np.testing.assert_array_equal(x[take].astype(int),x[take])
            part=amplitudes(x,region,take=take)
            scale=np.sqrt((abs(part)**2).sum(axis=0))
            test=abs(part.sum(axis=0))/scale
            control=null(part,scale,n=n,seed=SEED+8+j)
            overall=np.maximum(overall,control.max(axis=1))
            for i,h in enumerate(PERIOD):
                rows.append(dict(mask=kind,coordinate=key,period=h,sites=take.sum(),
                   amplitude=abs(part[:,i].sum())/take.sum(),stat=test[i],
                   p=(1+np.count_nonzero(control[:,i]>=test[i]-1.e-10))/(1+n)))
    q=pd.DataFrame(rows)
    q['p_max']=(1+np.sum(overall[:,None]>=q.stat.values-1.e-10,axis=0))/(1+n)
    return q


def run():
    z=simulate()
    p.write('phase_injection',z)
    print(z[z.half==60.].to_string(index=False),flush=True)
    q=periodicity()
    p.write('lattice',q)
    print(q.nlargest(6,'stat').to_string(index=False))


if __name__=='__main__':
    run()
