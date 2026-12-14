"""Z90c. Curvature bias with finite cells and non-Gaussian controls."""
import numpy as np
from . import racs_broadening as f

b=f.b
REPS=3999
CASES=['cell','heavy','source','field']


def baseline(z,rng,size,case):
    if case=='cell':
        # Same empirical conditional law for all draws in a cell including events.
        x=np.zeros((size,len(z.w)))
        for e,c in z.members:
            j=np.r_[e,c]
            x[:,j]=rng.choice(z.w.lr.values[c],size=(size,len(j)),replace=True)
        return x
    # A heavy-tailed common comparison population, not fixed to the observations.
    scale=np.where(rng.random((size,len(z.w)))<.08,.20,.035)
    return rng.standard_normal(scale.shape)*scale


def draws(z,rng,size,case,p,s):
    x=baseline(z,rng,size,case)
    if case=='field':
        ids,ref=np.unique(z.w.p_field.values[z.y],return_inverse=True)
        active=(rng.random((size,len(ids)))<p)[:,ref]
    elif case=='source':
        active=rng.random((size,z.y.sum()))<p
    elif case in ['heavy','cell']:
        active=np.ones((size,z.y.sum()))
    else:
        raise ValueError('simulation type')
    x[:,z.y]+=active*rng.standard_normal(active.shape)*s
    return x


def calculate(z,x):
    h=[]
    for k in [8.,16.]:
        d=k*(x[:,z.ec.i]-x[:,z.ec.j])
        c=k*(x[:,z.cc.i]-x[:,z.cc.j])
        scale=np.cos(c)@z.cc.weight
        r=np.hypot(np.cos(d)@z.ec.weight,np.sin(d)@z.ec.weight)
        h.append(np.divide(r,scale,out=np.full_like(r,np.nan),where=scale>f.MIN))
    return np.c_[h[0],h[1],h[1]-h[0]**4]


def simulate(z,p,s,seed,case,reps=REPS):
    rng=np.random.default_rng(seed)
    return np.concatenate([calculate(z,draws(z,rng,min(48,reps-j),case,p,s))
                      for j in range(0,reps,48)])


def run():
    w=b.collect()
    records=[]
    for i,key in enumerate(b.TARGETS):
        z=b.build(b.select(w,key,'main'))
        obs=calculate(z,z.w.lr.values[None,:])[0]
        q=f.diagnostics(f.fold(f.phases(z),z.mass))[1]
        np.testing.assert_allclose(obs,[q[k][0] for k in ['r8','r16','curvature']],atol=1.e-12)
        for j,case in enumerate(CASES):
            p,s=(1.,f.gaussian(obs[0])) if j<2 else f.mixture(*obs[:2])
            seed=900013+10*i+j
            x=simulate(z,p,s,seed,case)
            for k,name in enumerate(['r8','r16','curvature']):
                y=x[:,k]
                y=y[np.isfinite(y)]
                data=dict(target=key,case=case,term=name,reps=REPS,seed=seed,p=p,scale=s,used=len(y),
                      observed=obs[k],mean=y.mean(),sd=y.std(ddof=1),q01=np.quantile(y,.01),
                      q99=np.quantile(y,.99),maximum=y.max(),exceed=(y>=obs[k]).sum(),
                      upper=(1+(y>=obs[k]).sum())/(len(y)+1))
                records.append(data)
                if k==2:
                    print(key,case,len(y),obs[k],data['mean'],data['sd'],data['upper'],flush=True)
    f.write('simulation',records)


if __name__=='__main__':
    run()
