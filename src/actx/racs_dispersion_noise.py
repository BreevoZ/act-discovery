"""Z89b. Equivalent log scatter and conditional measurement-error challenges."""
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import t,truncnorm
from . import racs_dispersion as m

b=m.b
SCENARIOS=['fit','shared','radial','independent','archive','four','control','equivalent']
SQ=np.sqrt(2./np.pi)
REPS=1999


def variance(w,scale=2.,archive=False):
    a=scale*w.noise.values
    c=(w.p_sigma if archive else w.p_random).values
    if np.any((a<=0.)|(c<=0.)):
        raise ValueError('positive fractional errors')
    var=(a*a+c*c)/w.F.values**2
    if archive:
        var=var+.07**2
    if not np.isfinite(var).all():
        raise ValueError('ratio variance')
    return var


def distance(pair,lr,v,keep):
    use=keep[pair.g]
    i,j=pair.i[use],pair.j[use]
    weight=pair.weight[use]
    weight=weight/weight.sum()
    return weight,abs(lr[i]-lr[j]),v[i]+v[j]


def expected(w,x,new=0.):
    """Folded-normal mean for independent zero-mean errors."""
    return SQ*(w@np.sqrt(x+new))


def solve(w,x,target):
    """Added pair variance. At a zero boundary retain the mismatch separately."""
    def f(z):
        return expected(w,x,z)-target
    if f(0.)>=0.:
        return 0.
    return brentq(f,0.,(target/SQ)**2+1.e-10,xtol=5.e-15)


def equivalent(z,v,keep):
    wc,yc,vc=distance(z.cc,z.w.lr.values,v,keep)
    we,ye,ve=distance(z.ec,z.w.lr.values,v,keep)
    target_c=wc@yc
    target_e=we@ye
    add=solve(wc,vc,target_c)
    extra=solve(we,ve+add,target_e)
    return dict(common=np.sqrt(add/2.),extra=np.sqrt(extra),
               control=target_c,cross=target_e,gap=target_e-target_c,
               noise_cc=expected(wc,vc),noise_ec=expected(we,ve),
               noise_gap=expected(we,ve)-expected(wc,vc),
               null_cc=expected(wc,vc,add),null_ec=expected(we,ve,add),
               null_gap=expected(we,ve,add)-expected(wc,vc,add),
               fitted_ec=expected(we,ve,add+extra),cc_residual=target_c-expected(wc,vc,add),
               ec_residual=target_e-expected(we,ve,add+extra))


def reestimate(z,v,meta,rows):
    estimate=equivalent(z,v,np.ones(len(z.mass),bool))
    for block,width,offset,group in b.blocks(z):
        ids=np.unique(group)
        k=len(ids)
        deletion=pd.DataFrame([equivalent(z,v,group!=g) for g in ids])
        for key in ['common','extra','noise_gap','null_gap']:
            val=estimate[key]
            se=deletion[key].std(ddof=0)*np.sqrt(k-1.)
            crit=t.isf(.0125,k-1)
            rows.append(dict(**meta,block=block,width=width,offset=offset,regions=k,term=key,
                        value=val,se=se,low=val-crit*se,high=val+crit*se,
                        min_delete=deletion[key].min(),max_delete=deletion[key].max()))
    return estimate


def truncate(rng,mu,sd,cut):
    """Draw the independent term conditional on the fixed field offset and both flux cuts."""
    l=mu+sd*rng.standard_normal(mu.shape)
    miss=abs(l)>cut
    original=miss.sum()
    for _ in range(12):
        if not miss.any():
            return l,original
        i,j=np.nonzero(miss)
        l[i,j]=mu[i,j]+sd[j]*rng.standard_normal(len(j))
        miss=abs(l)>cut
    # A gain beyond the flux cut can require a far-tail draw.
    i,j=np.nonzero(miss)
    if len(i):
        a=mu[i,j]
        s=sd[j]
        l[i,j]=truncnorm.rvs((-cut[j]-a)/s,(cut[j]-a)/s,loc=a,scale=s,random_state=rng)
    if np.any(abs(l)>cut+1.e-10):
        raise ArithmeticError('truncated error law')
    return l,original


def moments(l,z):
    def calc(p):
        v=abs(l[:,p.i]-l[:,p.j])
        return np.column_stack([v@p.weight,(v>.2)@p.weight,np.minimum(v,.1)@p.weight])
    a=calc(z.ec)
    c=calc(z.cc)
    return np.c_[a,c,a-c,b.difference(z.ec,l.T).T@z.ec.weight]


METRICS=['ec','ec_tail','ec_cap','cc','cc_tail','cc_cap','gap','tail_gap','cap_gap','signed']


def simulations(z,tag,fitted,seed,reps=REPS):
    if tag not in SCENARIOS:
        raise ValueError('simulation')
    w=z.w
    v=variance(w,4. if tag=='four' else 2.,tag=='archive')
    if tag=='independent':
        v=v+2.*.07**2
    if tag in ['control','equivalent']:
        v=v+fitted['common']**2
    if tag=='equivalent':
        v=v+z.y*fitted['extra']**2
    sd=np.sqrt(v)
    bound=2.*np.log(w.F.values/15.)
    one,early=np.unique(w.tile.values,return_inverse=True)
    two,late=np.unique(w.p_field.values,return_inverse=True)
    rng=np.random.default_rng(seed)
    runs=[]
    rejected=0
    for j in range(0,reps,64):
        size=min(reps-j,64)
        shift=np.zeros((size,len(w)))
        if tag in ['shared','radial']:
            shift=.07*(rng.standard_normal((size,len(two)))[:,late]-
                       rng.standard_normal((size,len(one)))[:,early])
            if tag=='radial':
                shift+=.07/3.*(rng.standard_normal((size,len(two)))[:,late]*w.p_radius.values-
                             rng.standard_normal((size,len(one)))[:,early]*w.radius.values)
        l,bad=truncate(rng,shift,sd,bound)
        rejected+=bad
        runs.append(moments(l,z))
    return np.concatenate(runs),rejected


def compare(out,z,target):
    models={}
    for scale,archive,name in [(2.,False,'fit'),(1.,False,'one'),(4.,False,'four'),(2.,True,'archive')]:
        meta=dict(target=target,model=name)
        v=variance(z.w,scale,archive)
        if name=='fit':
            estimate=reestimate(z,v,meta,out['estimate'])
        else:
            estimate=equivalent(z,v,np.ones(len(z.mass),bool))
        models[name]=estimate
        out['equivalent'].append(dict(**meta,**estimate))
    obs=moments(z.w.lr.values[None,:],z)[0]
    np.testing.assert_allclose([obs[0],obs[3],obs[6]],
                 [models['fit'][key] for key in ['cross','control','gap']],atol=1.e-12)
    for j,case in enumerate(SCENARIOS):
        seed=893001+100*b.TARGETS.index(target)+j
        sims,reject=simulations(z,case,models['fit'],seed)
        if sims.shape!=(REPS,len(METRICS)) or not np.isfinite(sims).all():
            raise ValueError('simulation dimensions')
        for i,key in enumerate(METRICS):
            x=sims[:,i]
            score=obs[i]
            out['stress'].append(dict(target=target,model=case,term=key,seed=seed,reps=REPS,
                 objects=len(z.w),rejected=reject,observed=score,mean=x.mean(),sd=x.std(ddof=1),
                 q01=np.quantile(x,.01),q99=np.quantile(x,.99),largest=x.max(),
                 upper=(1+(x>=score).sum())/(REPS+1),lower=(1+(x<=score).sum())/(REPS+1)))
        print(target,case,reject,sims[:,6].mean(),sims[:,6].std(),flush=True)


def run():
    w=b.collect()
    out={k:[] for k in ['estimate','equivalent','stress']}
    for target in b.TARGETS:
        z=b.build(b.select(w,target,'main'))
        compare(out,z,target)
    for k,rows in out.items():
        b.write(k,rows)
    print(pd.DataFrame(out['equivalent']).query('model=="fit"').to_string(index=False))


if __name__=='__main__':
    run()
