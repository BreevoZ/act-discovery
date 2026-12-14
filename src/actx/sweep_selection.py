"""Z41b. Conditional Gaussian diagnostic for extrema chosen before fresh mask shifts."""
import numpy as np
from scipy.stats import truncnorm,norm
from . import sweep_stats as a,bearing_residual as r
from .inference import group_sum

SEED=819524
DRAWS=30000
CANDIDATES=64
RULES=['native','coarse','joint','joint_grid']


def bounds(t,slope,observed):
    """Return all d where the selected sign and absolute maximum persist.

    t(d) = t + (d - observed)*slope. The final axis indexes the search.
    """
    winner=np.argmax(abs(t),axis=-1)[...,None]
    value=np.take_along_axis(t,winner,axis=-1)
    effect=np.sign(value)*np.take_along_axis(slope,winner,axis=-1)
    margin=abs(value)-np.concatenate([t,-t],axis=-1)
    delta=effect-np.concatenate([slope,-slope],axis=-1)
    along=np.divide(-margin,delta,out=np.zeros_like(delta),where=delta!=0.)
    lower=np.max(np.where(delta>0.,along,-np.inf),axis=-1)
    upper=np.min(np.where(delta<0.,along,np.inf),axis=-1)
    return observed+lower,observed+upper


def conditional(value,sd,lo,hi):
    if not np.all((lo<value)&(value<hi)&(sd>0.)):
        raise ValueError('truncation bound')
    u=truncnorm.cdf(value/sd,lo/sd,hi/sd)
    v=truncnorm.sf(value/sd,lo/sd,hi/sd)
    np.testing.assert_allclose(u+v,1.,atol=1.e-10)
    return 2.*np.minimum(u,v)


def scales(meta,orig,support,score):
    for width,offset in a.s.a.GEO:
        grid=a.s.a.merge_blocks(orig,width,offset)
        ng=np.array([len(np.unique(grid[use])) for use in support.T])
        n=ng[(meta.area=='west').values.astype(int)]
        p=group_sum(score,grid)
        yield width,offset,p*np.sqrt(n/(n-1.)),n,grid


def events(y,se,key):
    t=y[None,:]/se
    k,j=[int(np.argmax(abs(t[q]))) for q in (0,7)]
    if key[k]!=1089 or key[j]!=909 or abs(t[7,j])!=abs(t).max():
        raise ValueError('selection changed')
    return t


def limits(t,slope,value):
    a0,b0=bounds(t[0],slope[0],value)
    a1,b1=bounds(t[7],slope[7],value)
    a2,b2=bounds(t.ravel(),slope.ravel(),value)
    return [(a0,b0),(a1,b1),(max(a0,a1),min(b0,b1)),(max(a0,a2),min(b0,b2))]


def checks(z,prior):
    circle,old=a.x.x.collect(read_only=True)
    orig,support,meta,score,_=r.gather(circle,old)
    use=np.linalg.norm(score,axis=0)>1.e-14
    frame=meta.loc[use]
    original=frame.value.values
    old_score=score[:,use]
    rows=list(scales(frame,orig,support,old_score))
    se=np.array([np.linalg.norm(p,axis=0) for _,_,p,_,_ in rows])
    t=events(original,se,frame.index.values)
    west,data=a.b.select(z,prior,'west')
    np.testing.assert_array_equal(west,orig[support[:,1]])
    values=[a.b.apply(v) for v in a.b.measure(data)]
    point,du=[a.b.primary(v) for v in values[:2]]
    full_score=np.zeros((len(orig),len(point)))
    full_score[support[:,1]]=du
    # Check the original Z40 effects selected at the two scales.
    for h,key in enumerate([909,1089]):
        j=int(np.flatnonzero(frame.index==key)[0])
        np.testing.assert_allclose(full_score[:,2*h+1]+full_score[:,2*h],old_score[:,j],atol=1.e-12)
        np.testing.assert_allclose(point[2*h+1]+point[2*h],original[j],atol=1.e-12)
    for width,offset,u,n,grid in rows:
        count=len(np.unique(grid[support[:,1]]))
        dx=group_sum(full_score,grid)*np.sqrt(count/(count-1.))
        for j,(design,name) in enumerate(a.b.PRIMARY):
            value=point[j]
            var=dx[:,j]@dx[:,j]
            sd=np.sqrt(var)
            cov=dx[:,j]@u
            slope=cov[None,:]/var/se
            for rule,(left,right) in zip(RULES,limits(t,slope,value)):
                prob=conditional(value,sd,left,right)
                low,median,high=sd*truncnorm.ppf([.025,.5,.975],left/sd,right/sd)
                yield dict(width=width,offset=offset,groups=count,design=design,contrast=name,
                    rule=rule,observed=value,sd=sd,bottom=left,top=right,median=median,
                    low=low,high=high,ordinary=2.*norm.sf(abs(value)/sd),p=prob)


def experiment(tau,corr,law,seed,draws=DRAWS):
    """Select the largest of 64 old estimates. Simulate an equally indexed repeat."""
    rng=np.random.default_rng([SEED,seed])
    out=[]
    # Across positions the signed effects share corr. The two fields have
    # equal marginal scale and a cross-field correlation of tau.
    for start in range(0,draws,500):
        n=min(draws-start,500)
        def sky():
            return (np.sqrt(1.-corr)*rng.normal(size=(n,CANDIDATES))+
                np.sqrt(corr)*rng.normal(size=(n,1)))
        old=sky()
        repeat=tau*old+np.sqrt(1.-tau**2)*sky()
        if law=='student':
            scale=np.sqrt(3./rng.chisquare(5,size=(n,1)))
            old*=scale
            repeat*=scale
        chosen=np.argmax(abs(old),axis=1)
        value=(old-repeat)[np.arange(n),chosen]
        sd=np.sqrt(2.*(1.-tau))
        # Cov(old_i,old_w-repeat_w)/Var(old_w-repeat_w).
        slope=np.full_like(old,.5*corr)
        slope[np.arange(n),chosen]=.5
        low,high=bounds(old,slope,value)
        adjusted=conditional(value,sd,low,high)
        out.append(np.column_stack([2.*norm.sf(abs(value)/sd),adjusted]))
    return np.concatenate(out)


def trials():
    index=0
    for law in ['normal','student']:
        for corr in [0.,.4]:
            for tau in [0.,.65]:
                q=experiment(tau,corr,law,index)
                for j,label in enumerate(['ordinary','conditional']):
                    val=q[:,j]
                    yield dict(law=law,repeat=tau,common=corr,method=label,draws=len(val),
                       tests=CANDIDATES,seed=SEED,index=index,p01=np.mean(val<=.01),
                       p05=np.mean(val<=.05),p10=np.mean(val<=.1),median=np.median(val))
                index+=1


def run():
    z,prior,_=a.x.collect(read_only=True)
    out=dict(conditional=list(checks(z,prior)),simulation=list(trials()))
    a.finish(out)
    for line in out['conditional']:
        if line['width']==6. and line['rule']=='joint_grid':
            print(line)


if __name__=='__main__':
    run()
