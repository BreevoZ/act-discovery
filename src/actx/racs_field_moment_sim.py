"""Z91. Source and field variance laws with identical single-event predictions."""
import numpy as np
from scipy.optimize import brentq
from . import racs_field_moment as m,racs_broadening_sim as sim

f,b=m.f,m.b
REPS=1999
LEVELS=[0.,.5,1.]


def gamma_shape(a,d):
    """V ~ Gamma(alpha, theta) gives H(t)=(1+theta*t^2/2)^(-alpha)."""
    if not (0.<a<1. and a**4<d<a):
        raise ValueError('no interior Gamma variance law')
    beta=np.log(d)/np.log(a)
    fn=lambda x:np.log1p(4.*x)/np.log1p(x)-beta
    x=brentq(fn,1.e-10,1.e10,xtol=1.e-14)
    return -np.log(a)/np.log1p(x),x/32.


def kernel(family,params,t):
    p,s=params
    if family=='two':
        return m.f.model(p,s,t)
    if family=='gamma':
        return (1.+s*t*t/2.)**(-p)
    raise ValueError('unknown variance law')


def generate(z,rng,family,params,share,size,pair):
    x=sim.baseline(z,rng,size,'heavy')
    e=np.concatenate([j for j,k in z.members])
    g=np.repeat(pair.field,z.mass)
    n=pair.field.max()+1
    p,s=params
    def variance(shape):
        if family=='two':
            return (rng.random(shape)<p)*s*s
        if family=='gamma':
            return rng.gamma(p,s,size=shape)
        raise ValueError('family')
    # A random subset of fields has perfectly shared V. All others draw per source.
    common=rng.random((size,n))<share
    shared=variance((size,n))
    source=variance((size,len(e)))
    v=np.where(common[:,g],shared[:,g],source)
    x[:,e]+=rng.standard_normal(v.shape)*np.sqrt(v)
    return x


def summarize(z,fmt,pair,x):
    values=(*m.cosine(z,x,m.PRIMARY,fmt),*m.cosine(z,x,16.,fmt))
    h=m.measures(pair,values,np.ones(len(z.mass),bool))
    return {k:h[k] for k in ['Q','deficit','excess','separation']}


def sample(z,key,family,loc,out):
    pair=m.pairs(z,'main')
    fmt=m.group_rates(z,True),m.group_rates(z,False)
    obs=summarize(z,fmt,pair,z.w.lr.values[None,:])
    lo,hi=sim.calculate(z,z.w.lr.values[None,:])[0,:2]
    params=(f.mixture if family=='two' else gamma_shape)(lo,hi)
    mu=kernel(family,params,m.PRIMARY)
    np.testing.assert_allclose([kernel(family,params,i) for i in [8.,16.]],[lo,hi],atol=1.e-12)
    vals={}
    seeds={}
    for j,share in enumerate(LEVELS):
        seed=911103+10*loc+j
        seeds[share]=seed
        rng=np.random.default_rng(seed)
        runs=[]
        for start in range(0,REPS,48):
            x=generate(z,rng,family,params,share,min(REPS-start,48),pair)
            runs.append(summarize(z,fmt,pair,x))
        vals[share]={k:np.concatenate([a[k] for a in runs]) for k in obs}
    for share in LEVELS:
        q=share*hi+(1.-share)*mu**2
        exp=dict(Q=q,deficit=hi-q,excess=q-mu**2,separation=hi-mu**2)
        for name,value in obs.items():
            y=vals[share][name]
            y=y[np.isfinite(y)]
            v=value[0]
            threshold=np.nan
            power=np.nan
            if name in ['deficit','excess']:
                ref=1. if name=='deficit' else 0.
                threshold=np.nanquantile(vals[ref][name],.9875)
                power=(y>threshold).mean()
            out.append(dict(target=key,family=family,share=share,seed=seeds[share],
                       term=name,reps=REPS,n=len(y),param1=params[0],param2=params[1],
                       observed=v,model=exp[name],mean=y.mean(),sd=y.std(ddof=1),
                       q0125=np.quantile(y,.0125),q9875=np.quantile(y,.9875),
                       upper=(1+(y>=v).sum())/(len(y)+1),lower=(1+(y<=v).sum())/(len(y)+1),
                       threshold=threshold,rejection=power))
        print(key,family,share,obs['deficit'][0],vals[share]['deficit'].mean(),flush=True)


def run():
    w=b.collect()
    rows=[]
    for i,key in enumerate(b.TARGETS):
        z=b.build(b.select(w,key,'main'))
        for j,family in enumerate(['two','gamma']):
            sample(z,key,family,2*i+j,rows)
    m.write('simulation',rows)


if __name__=='__main__':
    run()
