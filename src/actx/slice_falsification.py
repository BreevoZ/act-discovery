"""Z26g. Falsification under omitted structure with the same optical projection."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cylinder_controls as m
from .compact import write_csv

SEED=6026817
CASES=['tilt','spread','band','coupled','mixture']
SHAPE=np.array([.21,-.13,-.07])
COUNTS=[3,6,12,24]
MODELS=['main','joint']
OUTCOMES=['noise','hidden','core','injected','recovered']
N=2048
AREAS=96
DRAWS=2048


def draw(rng,n,mode,latent):
    uv=rng.random((len(latent),n,2))
    pos=latent[:,None]>0.
    if mode=='tilt':
        slope=rng.uniform(-4.,4.,size=(len(pos),1,2))+latent[:,None,None]*np.array([-4.,2.])
        return np.divide(np.log1p(uv*np.expm1(slope)),slope,out=uv.copy(),where=slope!=0.)
    if mode=='spread':
        nu=np.where(pos,.65,1.6)
        uv[:,:,0]=rng.beta(nu,nu,size=uv.shape[:2])
    elif mode=='band':
        u=uv[:,:,0]
        uv[:,:,0]=np.where(pos,.6*u+.4*(u>.5),u)
    elif mode=='coupled':
        linked=rng.random(uv.shape[:2])<.45
        uv[:,:,1]=np.where(linked,np.where(pos,uv[:,:,0],1.-uv[:,:,0]),uv[:,:,1])
    elif mode=='mixture':
        inside=rng.random(uv.shape[:2])<np.where(pos,.55,.25)
        scale=np.broadcast_to(np.where(pos,.45,.10),inside.shape)
        v=np.abs(rng.normal(size=inside.shape))*scale
        while np.any(v>=1.):
            bad=v>=1.
            v[bad]=np.abs(rng.normal(size=bad.sum()))*scale[bad]
        uv[:,:,0]=np.where(inside,uv[:,:,0]**4,uv[:,:,0])
        uv[:,:,1]=np.where(inside,v,uv[:,:,1])
    else:
        raise ValueError('counterexample')
    return uv


def generate(j,mode,size):
    rng=np.random.default_rng([SEED,j])
    tab=pd.DataFrame(dict(chi=rng.uniform(1260.,1780.,size),ra=rng.uniform(0.,5.,size),
                          dec=rng.uniform(-3.,3.,size),kind=rng.integers(0,4,size)))
    count=rng.choice(COUNTS,size=size)
    latent=rng.choice([-1.,1.],size=size)
    t=np.zeros((size,9))
    t[:,0]=count
    t[:,6]=rng.poisson(.8+.45*latent)
    t[:,7]=2*rng.binomial(count,.5)-count
    t[:,8]=count+rng.uniform(0.,1.,size)
    noise=rng.standard_normal(size)
    intercept=rng.normal()
    rng=np.random.default_rng([SEED,723,j,CASES.index(mode)])
    for n in COUNTS:
        ok=count==n
        uv=draw(rng,n,mode,latent[ok])
        mean=uv.mean(axis=1)
        r=uv-mean[:,None,:]
        t[ok,1:3]=mean
        t[ok,3:5]=(r*r).sum(axis=1)
        t[ok,5]=(r[:,:,0]*r[:,:,1]).sum(axis=1)
    # Avoid nested OpenMP within the independent area pool.
    x=m.c.ss.scores(count,t[:,1:3]*count[:,None],t[:,3:6],workers=1)
    baseline=intercept+.23*np.log(count)+.1*(np.floor(tab.chi.values/50.)-30.)+.12*tab.kind.values
    baseline+=.5*t[:,1]-.4*t[:,2]**2+np.log(count)*t[:,1]*t[:,2]
    eps=baseline+noise
    core=(t[:,6]-.8)/np.sqrt(.8+.45**2)
    y=np.column_stack([eps,eps+latent,eps+core,eps+x@SHAPE])
    return tab,t,x,latent,y,baseline


def region(j,mode,size=N):
    tab,t,x,latent,y,baseline=generate(j,mode,size)
    groups=latent>0.
    stats=np.stack([np.r_[len(x[mask]),x[mask].sum(axis=0),(x[mask].T@x[mask]).ravel()]
                    for mask in [~groups,groups]])
    score=[]
    gram=[]
    power=[]
    for model in MODELS:
        net,p,_=m.projection(tab,t,x,model)
        np.testing.assert_allclose(net.T@baseline,0.,atol=2.e-8)
        v=net.T@y
        np.testing.assert_allclose((v[:3,3]-v[:3,0])/p[:3],SHAPE,atol=1.e-9)
        if model=='joint':
            np.testing.assert_allclose(v[:,2],v[:,0],atol=2.e-8)
        score.append(np.column_stack([v,v[:,3]-v[:,0]]))
        gram.append(net.T@net)
        power.append(p)
    return np.array(score),np.array(gram),np.array(power),stats


def optical(stats):
    raw=stats.sum(axis=0)
    for label,z in zip(['minus','plus','all'],[raw[0],raw[1],raw.sum(axis=0)]):
        n=z[0]
        mu=z[1:4]/n
        cov=z[4:].reshape(3,3)/n-np.outer(mu,mu)
        sd=np.sqrt(cov.diagonal())
        corr=cov/np.outer(sd,sd)
        yield dict(group=label,n=n,U=mu[0],V=mu[1],J=mu[2],sd_U=sd[0],sd_V=sd[1],
                   sd_J=sd[2],uv=corr[0,1],uj=corr[0,2],vj=corr[1,2])


def calibration(seed,gram,power,draws=DRAWS):
    """Gaussian independent galaxy noise on fixed realized designs. H is dependent."""
    np.testing.assert_allclose(np.diagonal(gram,axis1=1,axis2=2),power,rtol=1.e-9,atol=1.e-8)
    # Use the first three residuals as a basis, avoiding an arbitrary eigenspace.
    lower=np.linalg.cholesky(gram[:,:3,:3])
    basis=np.linalg.solve(lower,gram[:,:3,:])
    np.testing.assert_allclose(basis.transpose(0,2,1)@basis,gram,rtol=1.e-9,atol=1.e-8)
    rng=np.random.default_rng(seed)
    g=len(power)
    iid=rng.normal(size=(draws,g,3))
    raw=np.einsum('dgi,gij->dgj',iid,basis)
    full=power.sum(axis=0)
    b=raw.sum(axis=1)/full
    u=(raw-power*b[:,None,:])/full
    se=np.linalg.norm(u,axis=1)*np.sqrt(g/(g-1.))
    t=b/se
    p=2.*student.sf(abs(t),g-1)
    for i,term in enumerate(m.cx.TERMS):
        yield dict(term=term,trials=draws,areas=g,rate=(p[:,i]<.05).mean(),
              rms=np.sqrt(np.mean(t[:,i]**2)),ratio=se[:,i].mean()*np.sqrt(full[i]))
    yield dict(term='Holm3',trials=draws,areas=g,rate=(p[:,:3].min(axis=1)<.05/3.).mean())


def fits(score,gram,power):
    for k,term in enumerate(m.cx.TERMS):
        main,u0,_=m.a.scalar(power[:,0,k],score[:,0,k])
        for j,model in enumerate(MODELS):
            value,u,loo=m.a.scalar(power[:,j,k],score[:,j,k])
            code=np.arange(len(power))
            err=m.errors(u,code)
            paired=m.errors(u-u0,code)
            for l,field in enumerate(OUTCOMES):
                yield dict(model=model,term=term,field=field,value=value[l],se=err[l],
                           low=loo[:,l].min(),high=loo[:,l].max(),
                           change=value[l]-main[l],change_se=paired[l])


def run():
    trials=[]
    contrasts=[]
    design=[]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for i,key in enumerate(CASES):
            rows=list(pool.map(lambda j:region(j,key),range(AREAS)))
            score,gram,power,stats=map(np.stack,zip(*rows))
            design.extend(dict(case=key,**v) for v in optical(stats))
            contrasts.extend(dict(case=key,**v) for v in fits(score,gram,power))
            for j,model in enumerate(MODELS):
                trials.extend(dict(case=key,model=model,**v) for v in
                              calibration([SEED,923,i,j],gram[:,j],power[:,j]))
            print(key,flush=True)
    frame=pd.DataFrame(contrasts)
    print(frame[(frame.field=='hidden')&(frame.term!='H')][
          ['case','model','term','value','se']].round(5).to_string(index=False))
    write_csv(m.c.OUT/'slice_falsification.csv',frame)
    write_csv(m.c.OUT/'slice_design.csv',pd.DataFrame(design))
    write_csv(m.c.OUT/'slice_calibration.csv',pd.DataFrame(trials))


if __name__=='__main__':
    run()
