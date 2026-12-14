"""Z114. Nonlinear, six-parameter Gaussian refits on simulated sky cutouts."""
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from . import racs_gaussian as a

SN=(25.,100.,400.)
CASES=['beam','large','crossed','annulus','hybrid']


def model(xy,param):
    """Source coordinates whitened at the nominal shape. Return prediction and Jacobian."""
    loga,x0,y0,xx,xy0,yy=param.T[:,:,None]
    x=xy[:,0]-x0
    y=xy[:,1]-y0
    r=xx*x+xy0*y
    s=yy*y+xy0*x
    v=np.exp(loga-.5*(r*x+s*y))
    return v,np.stack([v,v*r,v*s,-.5*v*x*x,-v*x*y,-.5*v*y*y],axis=-1)


def params(n):
    return np.broadcast_to(np.array([0.,0.,0.,1.,0.,1.]),(n,6)).copy()


def solve(xy,images,start=None,steps=24):
    """Unweighted LS with free center and precision matrix, converging to the local fit."""
    n=len(images)
    p=params(n) if start is None else start.copy()
    status=np.zeros(n,int)
    for i in range(steps):
        ids=np.flatnonzero(status==0)
        if not len(ids):
            break
        pred,j=model(xy,p[ids])
        grad=j.transpose(0,2,1)
        h=grad@j
        r=grad@(images[ids]-pred)[:,:,None]
        step=np.linalg.solve(h,r)[:,:,0]
        update=p[ids]+step
        la,x,y,xx,c,yy=update.T
        valid=(abs(la)<5.)&(xx>0.)&(xx*yy-c*c>0.)&np.isfinite(update).all(axis=1)
        status[ids[~valid]]=-1
        p[ids[valid]]=update[valid]
        done=valid&(np.max(abs(step),axis=1)<1.e-9)
        status[ids[done]]=i+1
    loga,x,y,xx,c,yy=p.T
    vals=np.stack([loga,loga-.5*np.log(xx*yy-c*c)],axis=1)
    return p,vals,status


def profiles(name):
    s=a.ellipse(3.,3.)
    noise=s
    mix=1.
    if name=='large':
        noise=a.BEST*s
    elif name=='crossed':
        s=a.ellipse(3.5,2.2,.52)
        noise=a.ellipse(4.3,2.1,-.64)
    elif name in ['annulus','hybrid']:
        mix=0. if name=='annulus' else .10
    elif name!='beam':
        raise ValueError(name)
    return s,noise,mix


def setup(name,n=43,pad=88):
    """Form the exact covariance for the finite FFT grid and harmonic line ensemble."""
    if pad<n or pad%2:
        raise ValueError('padding')
    s,c,mix=profiles(name)
    coords=a.coordinates(n,1.,(.25,-.37))
    xy=coords.reshape(-1,2)@np.linalg.inv(np.linalg.cholesky(s)).T
    response=a.filters(coords,s)
    h=response.reshape(2,-1)
    freq=np.fft.fftfreq(pad)*2.*np.pi
    k=np.stack(np.meshgrid(freq,freq),axis=-1)
    density=np.exp(-.5*np.sum((k@c)*k,axis=-1))
    neg=-np.arange(pad)
    density=.5*(density+density[neg][:,neg])
    density/=density.mean()
    f=np.fft.fft2(response,s=(pad,pad),axes=(-2,-1))
    cov=np.einsum('iab,jab,ab->ij',f,f.conj(),density).real/pad**2
    theta=np.pi*np.arange(16)/16.
    phase=np.sqrt(.63)*np.stack([np.cos(theta),np.sin(theta)],axis=1)@xy.T
    lines=np.concatenate([np.cos(phase),np.sin(phase)])/np.sqrt(len(theta))
    lin=h@lines.T
    exact=mix*cov+(1.-mix)*(lin@lin.T)
    analytic=mix*a.stationary(s,c)+(1.-mix)*a.ring(.63)
    return xy,h,np.sqrt(density[:,:pad//2+1]),lines,mix,exact,analytic


def noise(rng,n,count,spectrum,lines,mix):
    result=np.zeros((count,n*n))
    if mix>0.:
        p=len(spectrum)
        white=rng.standard_normal((count,p,p))
        sample=np.fft.irfft2(np.fft.rfft2(white)*spectrum)
        result+=np.sqrt(mix)*sample[:,:n,:n].reshape(count,-1)
    if mix<1.:
        result+=np.sqrt(1.-mix)*(rng.standard_normal((count,len(lines)))@lines)
    return result


def assess(obs,exact):
    centered=obs-obs.mean(axis=0)
    n=len(obs)
    measured=centered.T@centered/n
    raw=a.summary(measured)
    target=a.summary(exact)
    r=centered[:,1]-centered[:,0]
    residual=centered[:,1]-raw['weight']*r
    stderr=(residual*r).std()/np.sqrt(n)/np.mean(r*r)
    sn=np.sqrt(n)
    return dict(**raw,peak_bias=obs[:,0].mean(),total_bias=obs[:,1].mean(),se=stderr,
               se_peak=(centered[:,0]**2).std()/sn,se_total=(centered[:,1]**2).std()/sn,
               se_cross=centered.prod(axis=1).std()/sn,excess=raw['weight']-target['weight'],
               at_linear=np.var(obs[:,1]-target['weight']*(obs[:,1]-obs[:,0])),
               max_cov_error=np.max(abs(measured-exact)))


def experiment(name,n=43,batch=64,repeats=64):
    xy,h,spectrum,lines,mix,exact,truth=setup(name,n)
    seed=827201+CASES.index(name)
    rng=np.random.default_rng(seed)
    base=model(xy,params(1))[0]
    rows=[]
    data={sn:[] for sn in SN}
    linear=[]
    probes=[]
    for t in range(repeats):
        err=noise(rng,n,batch,spectrum,lines,mix)
        linear.append(err@h.T)
        for sn in SN:
            images=base+err/sn
            p,v,status=solve(xy,images)
            data[sn].append(np.c_[sn*v,status])
            if t==0:
                start=params(batch)+np.array([.04,.12,-.07,.05,.07,-.04])
                alt,u,ok=solve(xy,images,start)
                g=(ok>0)&(status>0)
                probes.append(dict(case=name,snr=sn,n=batch,converged=g.sum(),
                         change=abs(p[g]-alt[g]).max(),output=abs(v[g]-u[g]).max()))
    lin=np.concatenate(linear)
    info=dict(case=name,seed=seed,draws=len(lin),pixel_weight=a.summary(exact)['weight'],
              limit=a.summary(truth)['weight'],peak_ref=exact[0,0],total_ref=exact[1,1],
              cross_ref=exact[0,1],minimum_ref=a.summary(exact)['minimum'])
    rows.append(dict(**info,snr=0,n=len(lin),skipped=0,invalid=0,max_iter=0,rms_delta=0.,
                     delta_weight=0.,delta_cov=0.,**assess(lin,exact)))
    for sn in SN:
        raw=np.concatenate(data[sn])
        use=raw[:,2]>0.
        nonlinear=raw[use,:2]
        fit=assess(nonlinear,exact)
        ref=assess(lin[use],exact)
        dif=nonlinear-lin[use]
        rows.append(dict(**info,snr=sn,n=use.sum(),skipped=(raw[:,2]==0.).sum(),
              invalid=(raw[:,2]<0.).sum(),max_iter=raw[:,2].max(),rms_delta=np.sqrt(np.mean(dif**2)),
              delta_weight=fit['weight']-ref['weight'],
              delta_cov=max(abs(fit[k]-ref[k]) for k in ['peak','total','cross']),**fit))
    print(name,len(lin),'weight error',np.round([r['delta_weight'] for r in rows],6),
          'excluded',sum(r['skipped']+r['invalid'] for r in rows),flush=True)
    return rows,probes


def run():
    with ThreadPoolExecutor(max_workers=2) as pool:
        trials=list(pool.map(experiment,CASES))
    rows=[r for t,_ in trials for r in t]
    check=[v for _,q in trials for v in q]
    a.write('refits',rows)
    a.write('starts',check)
    print(a.pd.DataFrame(rows)[['case','snr','pixel_weight','weight','se','rms_delta','minimum']].
          round(6).to_string(index=False))


if __name__=='__main__':
    run()
