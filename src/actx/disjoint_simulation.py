"""Independent tests of disjoint sign cancellation and projection effects."""
import numpy as np
import pandas as pd
from . import disjoint as g,disjoint_data as d
from .compact import write_csv


def terms(v,lo,hi):
    # The first two columns form one angular pair, the other two the second.
    def signed(a,b):
        z=v[:,a]-v[:,b]
        return np.sign(z)*((np.abs(z)>=lo)&(np.abs(z)<hi))
    a=signed(0,2)*signed(1,3)
    b=signed(0,3)*signed(1,2)
    return a+b,abs(a)+abs(b)


def models(rng,n):
    z=rng.normal(size=(n,4))
    retain=np.ones(n,bool)
    yield 'iid',z*675.,retain,'near'
    h=z*np.array([180.,260.,980.,1400.])
    yield 'unequal',h,retain,'near'
    yield 'unequal_R',h,g.q.means(h)[1]<2500.,'near'
    # Apply the same pair-mean bound to each active term via separate handling below.
    yield 'unequal_gap',h,retain,'near'
    edge=h+rng.uniform(-6000.,6000.,(n,1))
    yield 'edge',edge,(abs(edge)<6000.).all(axis=1),'near'
    yield 'at_edge',h,(h>0.).all(axis=1),'near'
    out=h.copy()
    out[:,3]=rng.exponential(900.,n)+600.
    yield 'one_exception',out,retain,'near'
    split=rng.uniform(-15000.,15000.,(n,2))
    projected=z*330.+np.repeat(split,2,axis=1)
    yield 'independent_pairs',projected,retain,'near'
    yield 'independent_pairs',projected,retain,'far'
    shuffled=np.take_along_axis(projected,rng.random((n,4)).argsort(axis=1),axis=1)
    yield 'shuffled_pairs',shuffled,retain,'near'
    yield 'shuffled_pairs',shuffled,retain,'far'
    yield 'separated_1500',z*450.+np.array([-750.,-750.,750.,750.]),retain,'near'


def selected(v,lo,hi):
    """A selection on both edge means breaks the independent sign cancellation."""
    both=np.zeros((2,len(v)))
    for i,j in [(2,3),(3,2)]:
        x=v[:,0]-v[:,i]
        y=v[:,1]-v[:,j]
        ok=(abs(x)>=lo)&(abs(x)<hi)&(abs(y)>=lo)&(abs(y)<hi)
        ok&=abs((v[:,0]+v[:,i]-v[:,1]-v[:,j])*.5)<1000.
        both+=np.array([np.sign(x*y)*ok,ok.astype(float)])
    return both


def simulate(seed=108867,reps=1000000,batch=50000):
    rng=np.random.default_rng(seed)
    sums={}
    for start in range(0,reps,batch):
        for name,v,keep,band in models(rng,min(batch,reps-start)):
            sel=v[keep]
            fn=selected if name=='unequal_gap' else terms
            x,y=fn(sel,*g.WINDOWS[band])
            sums.setdefault((name,band),np.zeros(6))
            sums[name,band]+=np.array([len(sel),x.sum(),y.sum(),x@x,y@y,x@y])
    rows=[]
    for (name,band),(n,x,y,xx,yy,xy) in sums.items():
        est=x/y
        var=xx+est**2*yy-2.*est*xy
        err=np.sqrt(var/(1.-1./n))/y
        rows.append(dict(model=name,band=band,seed=seed,reps=reps,batch=batch,kept=n,terms=y,
                         signed=x,value=est,mcse=err))
    return pd.DataFrame(rows)


if __name__=='__main__':
    t=simulate()
    print(t[['model','band','terms','value','mcse']].to_string(index=False))
    write_csv(d.OUT/'disjoint_simulation.csv',t)
