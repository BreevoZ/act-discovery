"""Z14. Single-exception invariance and alternative generators of quartet scores."""
import numpy as np
import pandas as pd
from . import quartet_exception as e
from .compact import write_csv
from .velocity_data import OUT

SEED=721994


def models(n,rng):
    z=rng.normal(size=(n,4))
    scale=rng.uniform(180.,850.,(n,1))
    v=z*scale
    yield 'normal',v
    arbitrary=v.copy()
    arbitrary[:,3]=rng.uniform(-2700.,2700.,n)
    yield 'one_exception',arbitrary
    yield 'one_cold',z*np.array([700.,700.,700.,110.])
    yield 'exception_round30',np.rint(arbitrary/30.)*30.
    yield 'exception_round150',np.rint(arbitrary/150.)*150.
    yield 'double_exponential',rng.laplace(size=z.shape)*scale
    yield 'exchangeable_binary',rng.choice([-650.,650.],size=z.shape)+180.*z
    yield 'paired_scatter',z*np.array([220.,220.,980.,980.])
    yield 'alternating_scatter',z*np.array([220.,980.,220.,980.])
    yield 'nonuniform_depth',z*np.array([200.,400.,600.,1200.])
    centers=np.array([-700.,-700.,700.,700.])
    for s in [50.,120.,240.,480.,720.]:
        yield 'two_pairs_'+str(int(s)),z*s+centers
    p=rng.random(size=z.shape).argsort(axis=1)
    yield 'two_pairs_shuffled',np.take_along_axis(240.*z+centers,p,axis=1)


def generate(seed=SEED,draws=250000,batch=25000):
    sums={}
    origin={}
    rng=np.random.default_rng(seed)
    for start in range(0,draws,batch):
        for name,v in models(min(batch,draws-start),rng):
            r=e.q.means(v)[1]
            keep=(r>0.)&(r<2500.)
            x=e.direction(v[keep])
            T=e.harmonics(x,12)['T']
            A=1.5*x[:,0]**2-.5
            C=e.win(x*x)[:,0]
            pair=np.abs(x).max(axis=1)>=np.cos(np.deg2rad(25.))
            for band,take in [('all',r[keep]>0.),('upper',r[keep]>=1500.)]:
                for k,h,sel in [('T',T,take),('A',A,take),('C',C,take&pair),('p_pair25',pair.astype(float),take)]:
                    a=h[sel]
                    if not len(a):
                        continue
                    key=(name,band,k)
                    z=a-origin.setdefault(key,a[0])
                    sums.setdefault(key,np.zeros(3))
                    sums[key]+=np.array([len(z),z.sum(),z@z])
    out=[]
    for key,(n,total,ss) in sums.items():
        name,band,k=key
        mean=total/n
        if n<2 or ss/n<mean*mean:
            raise ValueError('simulation precision')
        out.append(dict(model=name,band=band,quantity=k,seed=seed,draws=draws,batch=batch,
                        n=int(n),value=origin[key]+mean,mcse=np.sqrt((ss/n-mean**2)/(n-1.))))
    return pd.DataFrame(out)


if __name__=='__main__':
    t=generate()
    write_csv(OUT/'exception_simulation.csv',t)
    print(t[t.band=='all'].pivot(index='model',columns='quantity',values='value'))
