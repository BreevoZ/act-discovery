"""Models that meet or violate the conditional directional null of Z13."""
import numpy as np
import pandas as pd
from . import quartet as q,quartet_data as d
from .compact import write_csv

NAMES=['A','win','H','P6','unnormalized']


def inputs(n,rng):
    z=rng.normal(size=(n,4))
    offsets=rng.normal(size=(n,1))*10000.
    scale=np.exp(rng.uniform(np.log(150.),np.log(1800.),size=(n,1)))
    v=offsets+z*scale
    yield 'isotropic',v,np.ones(n,bool)
    yield 'cut_by_angular_pair',v,np.abs(v[:,0]-v[:,1])<450.
    # Two distinct physical systems in the closest angular pairing.
    double=offsets+z*220.+np.array([-650.,-650.,650.,650.])
    yield 'two_pairs',double,np.ones(n,bool)
    order=rng.random(size=(n,4)).argsort(axis=1)
    yield 'permuted_pairs',np.take_along_axis(double,order,axis=1),np.ones(n,bool)
    yield 'triple',offsets+z*220.+np.array([0.,0.,0.,1500.]),np.ones(n,bool)
    yield 'different_noise',offsets+z*np.array([250.,250.,1000.,1000.]),np.ones(n,bool)
    yield 'one_hot',offsets+z*np.array([250.,250.,250.,1600.]),np.ones(n,bool)
    yield 'double_exponential',offsets+rng.laplace(size=(n,4))*scale,np.ones(n,bool)
    # An analyst choosing one galaxy as center and censoring all larger differences.
    yield 'central_window',v,(np.abs(v[:,1:]-v[:,:1])<1500.).all(1)


def generate(seed=444932,n=500000,batch=25000):
    rng=np.random.default_rng(seed)
    sums,origins={},{}
    for start in range(0,n,batch):
        m=min(n-start,batch)
        cost=np.tile([1.,4.,5.],(m,1))
        for name,v,selected in inputs(m,rng):
            t=q.marks(v,cost)
            r=q.means(v)[1]
            t['unnormalized']=t['A']*(r/1000.)**2
            values=np.column_stack([t[k] for k in NAMES])
            for label,check in [('all',selected),('cut',selected&(r<q.RMAX)),
                                ('upper',selected&(r>=1500.)&(r<q.RMAX))]:
                a=values[check]
                if not len(a):
                    continue
                # Subtract a fixed origin before accumulating. A constant win mark
                # then has exactly zero variance even in a small validation run.
                a=a-origins.setdefault((name,label),a[0].copy())
                sums.setdefault((name,label),np.zeros((len(NAMES),3)))
                sums[name,label]+=np.column_stack([np.full(len(NAMES),len(a)),
                                                  a.sum(axis=0),(a*a).sum(axis=0)])
    rows=[]
    for (model,band),info in sums.items():
        for k,(count,total,ss) in zip(NAMES,info):
            delta=total/count
            avg=delta+origins[model,band][NAMES.index(k)]
            if count<2 or ss/count<delta**2:
                raise ValueError('unstable simulation variance')
            error=np.sqrt((ss/count-delta**2)/(count-1.))
            rows.append(dict(model=model,band=band,quantity=k,seed=seed,draws=n,batch=batch,
                             kept=int(count),value=avg,mcse=error))
    return pd.DataFrame(rows)


if __name__=='__main__':
    t=generate()
    write_csv(d.OUT/'quartet_simulation.csv',t)
    print(t[t.band=='cut'].pivot(index='model',columns='quantity',values='value'))
