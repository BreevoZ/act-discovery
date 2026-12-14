"""Z114. Variance-optimal peak weight for Gaussian fits in correlated noise."""
import numpy as np
import pandas as pd
from scipy.linalg import eigvalsh
from scipy.signal import fftconvolve
from scipy.special import roots_laguerre
from .compact import ROOT,write_csv

BOUND=(3.+np.sqrt(2.))/4.
BEST=2.+np.sqrt(8.)


def write(name,rows):
    write_csv(ROOT/'results'/('racs_gaussian_'+name+'.csv'),pd.DataFrame(rows))


def ellipse(x,y,theta=0.):
    """Covariance in image coordinates given two standard deviations and angle in radians."""
    u=np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])
    return (u*np.square([x,y]))@u.T


def analytic(b):
    """Return covariance of log peak and log total, in units of inverse S/N squared."""
    b=np.asarray(b,float)
    if b.shape!=(2,) or not np.isfinite(b).all() or (b<=0.).any():
        raise ValueError('positive eigenvalues required')
    h=1./(b+2.)
    s=h.mean()
    u=(h*h).mean()
    c=s*(1.-s)-u
    scale=16.*np.sqrt(np.prod(b/(b+2.)))
    return scale*np.array([[s*s+u,c],[c,(1.-s)**2+u]])


def stationary(source,noise):
    return analytic(eigvalsh(noise,source))


def summary(cov):
    a,c=cov[0]
    d,b=cov[1]
    if not np.allclose(c,d) or min(np.linalg.eigvalsh(cov))< -1.e-10:
        raise ValueError('covariance')
    v=a+b-2.*c
    if v<1.e-12*max(a,b) or min(a,b)<0. or v<=0.:
        raise ValueError('unidentified peak weight')
    w=(b-c)/v
    # Evaluate the quadratic form directly to keep small minima interpretable.
    x=np.array([w,1.-w])
    cost=x@cov@x
    return dict(peak=a,total=b,cross=c,ratio=v,weight=w,minimum=max(0.,cost))


def mode(q):
    """Response to one unit-amplitude Fourier mode. q = k^T S k."""
    x=np.asarray(q)
    if np.any(x<0.):
        raise ValueError('wavenumber')
    return np.stack([2.*x,4.-2.*x],axis=-1)*np.exp(-.5*x)[...,None]


def ring(q):
    h=mode(q)
    return np.outer(h,h)


def integrate(b):
    """Independent Fourier integration for a Gaussian covariance using polar quadrature."""
    j,weight=roots_laguerre(48)
    phi=np.arange(128)*np.pi/128.
    norm=.5*(b[0]*np.cos(phi)**2+b[1]*np.sin(phi)**2)
    # Combine the Gaussian factor in the responses with the spectral density.
    q=j[:,None]/(1.+norm)
    val=np.stack([2.*q,4.-2.*q],axis=2)
    mix=.5*np.sqrt(np.prod(b))*weight[:,None]/(1.+norm)/len(phi)
    return np.einsum('ijk,ijl,ij->kl',val,val,mix)


def coordinates(n,spacing,offset=(0.,0.)):
    v=(np.arange(n)-(n-1)*.5)*spacing
    return np.stack(np.meshgrid(v,v),axis=-1)-np.array(offset)*spacing


def gaussian(pos,shape):
    return np.exp(-.5*np.sum((pos@np.linalg.inv(shape))*pos,axis=-1))


def filters(pos,source):
    """Linear influence of every pixel via a full six-column design, no symmetry assumed."""
    z=pos@np.linalg.inv(np.linalg.cholesky(source)).T
    x,y=z.reshape(-1,2).T
    a=np.exp(-.5*(x*x+y*y))
    jac=a[:,None]*np.column_stack([np.ones_like(a),x,y,.5*x*x,x*y,.5*y*y])
    grad=np.array([[1.,0.,0.,0.,0.,0.],[1.,0.,0.,.5,0.,.5]])
    out=grad@np.linalg.solve(jac.T@jac,jac.T)
    return out.reshape((2,)+pos.shape[:-1])


def discrete(source,noise,n,spacing,offset=(0.,0.)):
    """Sandwich with the finite, nonperiodic image covariance via linear convolution."""
    h=filters(coordinates(n,spacing,offset),source)
    corr=gaussian(coordinates(2*n-1,spacing),noise)
    smooth=np.stack([fftconvolve(k,corr,mode='same') for k in h])
    return np.einsum('ipq,jpq->ij',h,smooth)


def check():
    cases=[]
    for label,a,c,angle,phase in [
        ('circle',np.eye(2),np.eye(2),0.,(0.,0.)),
        ('matched',ellipse(1.3,.81,.3),ellipse(1.3,.81,.3),0.,(.2,-.4)),
        ('crossed',ellipse(1.5,.78,.3),ellipse(.99,1.3,-.2),-.5,(.29,.33)),
        ('unequal',ellipse(.7,1.4,.6),ellipse(1.7,.63,-.6),-1.2,(-.4,.25))]:
        for scale in [.5,1.,2.,BEST,8.]:
            noise=c*scale
            truth=stationary(a,noise)
            eig=eigvalsh(noise,a)
            fourier=integrate(eig)
            np.testing.assert_allclose(truth,fourier,atol=2.e-10,rtol=1.e-10)
            for tag,n,step in [('fine',111,.25),('half',59,.5),('short',17,.375),
                               ('coarse',13,1.6)]:
                exact=discrete(a,noise,n,step,phase)
                err=abs(exact-truth).max()
                if tag=='fine':
                    np.testing.assert_allclose(exact,truth,atol=2.e-8,rtol=2.e-8)
                s=summary(exact)
                cases.append(dict(shape=label,angle=angle,b=scale,eig0=eig[0],eig1=eig[1],
                   case=tag,n=n,step=step,weight=s['weight'],optimal=summary(truth)['weight'],
                   excess=s['weight']-summary(truth)['weight'],error=err,
                   error_fourier=abs(fourier-truth).max(),peak=s['peak'],total=s['total'],
                   cross=s['cross'],minimum=s['minimum']))
    return cases


def run():
    cases=check()
    write('sampling',cases)
    data=pd.DataFrame(cases)
    print(data.assign(change=abs(data.excess)).groupby('case')[
          ['error_fourier','error','change','weight']].max().to_string())
    rows=[]
    for b in np.unique(np.r_[np.logspace(-3,3,301),BEST,2.,.5]):
        r=summary(analytic([b,b]))
        np.testing.assert_allclose(r['weight'],(b*b+b+2.)/(b*b+4.),atol=2.e-12)
        rows.append(dict(b=b,**r))
    write('proportional',rows)
    print('max',max(rows,key=lambda x:x['weight']))
    rng=np.random.default_rng(3980112)
    draws=[]
    for i in range(1024):
        eigs=10**rng.uniform(-3.,3.,(4,2))
        p=rng.dirichlet(np.ones(len(eigs)))
        c=np.stack([analytic(v) for v in eigs])
        direct=summary(np.einsum('i,ijk->jk',p,c))
        w=np.array([summary(a)['weight'] for a in c])
        v=np.array([summary(a)['ratio'] for a in c])
        np.testing.assert_allclose(direct['weight'],np.average(w,weights=v*p),atol=1.e-12)
        if not .5<=w.min()<=w.max()<=BOUND:
            raise ValueError('mixture limit')
        draws.append(dict(trial=i,wmin=w.min(),wmax=w.max(),**direct))
    write('mixtures',draws)
    rows=[]
    for q in np.arange(1,400)/200.:
        if abs(q-1.)<1.e-10:
            continue
        for mix in [0.,.01,.05,.10,.25,.5]:
            m=(1.-mix)*ring(q)+mix*analytic([1.,1.])
            s=summary(m)
            if mix==0:
                np.testing.assert_allclose(s['weight'],(1.-q/2.)/(1.-q),rtol=1.e-9)
            rows.append(dict(q=q,mix=mix,**s))
    write('modes',rows)
    t=pd.DataFrame(rows)
    print(t[np.isclose(t.q,.63)].drop_duplicates(['mix']).round(5).to_string(index=False))


if __name__=='__main__':
    run()
