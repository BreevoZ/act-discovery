"""Z89. Compare ACT-associated and other radio sources in identical pairs of fields."""
import numpy as np
import pandas as pd
from . import racs_dispersion_sample as b


def distances(p,x,cap=None,power=1.):
    d=abs(b.difference(p,x))
    if cap is not None:
        d=np.minimum(d,cap)
    return b.per_cell(p,d**power)


def terms(z,case):
    w=z.w
    lr=w.lr.values
    def gap(x,**opts):
        return distances(z.ec,x,**opts)-distances(z.cc,x,**opts)
    a=distances(z.ec,lr)
    v=distances(z.cc,lr)
    result=dict(ec=a,cc=v,gap=a-v,square=gap(lr,power=2.),
         cap10=gap(lr,cap=.1),cap20=gap(lr,cap=.2),cap40=gap(lr,cap=.4),
         peak=gap(w.pk.values),shape_gap=gap(lr-w.pk.values),
         local=gap(w.D.values),chord=gap(np.exp(10.j*lr),power=2.))
    if case=='within':
        ee=b.layout(z.members,'ee')
        h=distances(ee,lr)
        result.update(ee=h,both=h-v,energy=2.*a-h-v,
             variance=.5*(distances(ee,lr,power=2.)-distances(z.cc,lr,power=2.)))
    checks=dict(signed=lr,flux=np.log(w.F.values),width=w.wide.values,
            width2=w.p_wide.values,sep=w.sep.values,noise=w.noise.values,
            noise2=w.p_noise.values,radius=w.radius.values,radius2=w.p_radius.values,
            isolation=np.log(np.minimum(w.near,w.p_near).values),
            random2=w.p_random.values/w.F.values,noise1=2.*w.noise.values/w.F.values)
    result.update({k:b.per_cell(z.ec,b.difference(z.ec,t)) for k,t in checks.items()})
    return result


def shuffle(values,m,labels):
    n=len(values)-m
    if m<1 or n<2 or labels.shape[1]!=len(values) or not (labels.sum(axis=1)==m).all():
        raise ValueError('assignment counts')
    x=abs(values[None,:]-values[:,None])
    c=1.-labels
    cdist=c@x
    ec=(labels*cdist).sum(axis=1)/(m*n)
    cc=(c*cdist).sum(axis=1)/(n*(n-1))
    return ec-cc


def reference(z,seed,observed,reps=9999):
    rng=np.random.default_rng(seed)
    lr=z.w.lr.values
    acc=np.zeros(reps+1)
    for e,c in z.members:
        ids=np.r_[e,c]
        n=len(ids)
        m=len(e)
        # Each row is an independent uniform subset with m event labels.
        a=rng.random((reps,n))
        order=np.argpartition(a,m-1,axis=1)[:,:m]
        h=np.zeros((reps+1,n))
        h[0,:m]=1.
        h[np.arange(reps)[:,None]+1,order]=1.
        acc+=m*shuffle(lr[ids],m,h)
    acc/=z.mass.sum()
    np.testing.assert_allclose(acc[0],observed,atol=1.e-12)
    sim=acc[1:]
    r=np.sum(sim>=observed-1.e-13)
    both=np.sum(abs(sim)>=abs(observed)-1.e-13)
    return dict(seed=seed,reps=reps,value=observed,mean=sim.mean(),sd=sim.std(ddof=1),
                q01=np.quantile(sim,.01),q99=np.quantile(sim,.99),max_sim=sim.max(),
                exceed=r,upper=(r+1)/(reps+1),abs_exceed=both,two=(both+1)/(reps+1))


def run():
    w=b.collect()
    out={k:[] for k in ['main','grid','delete','balance','shuffle']}
    for z,meta in b.datasets(w):
        out['balance'].append(dict(**meta,**b.summary(z)))
        values=terms(z,meta['case'])
        b.inference(out,meta,z,values)
        if meta['case']=='main':
            point=np.average(values['gap'],weights=z.mass)
            seed=89038+b.TARGETS.index(meta['target'])
            out['shuffle'].append(dict(**meta,**reference(z,seed,point)))
            print(meta,b.summary(z),point,flush=True)
    for k,records in out.items():
        b.write(k,records)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
