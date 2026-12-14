"""Z115. Predictive log-loss response under arbitrary stationary image power."""
import numpy as np
from scipy.special import expit,roots_hermitenorm
from scipy.integrate import quad
from . import racs_gaussian_envelope as e

a=e.a


def effect_limit(w):
    """Sharp scale for the positive part of Z R. Applies for w >= 1."""
    c=2.*w-1.
    if c<1. or not np.isfinite(c):
        raise ValueError('weight')
    s=2./(2.*c-1.+np.hypot(2.*c,1.))
    return s,8.*s*(1.-c*s)*np.exp(s-1.)


def bound(w0,w1,normal=False):
    if not 1.<=w0<=w1:
        raise ValueError('endpoints')
    if normal:
        return (w1-w0)*effect_limit((w0+w1)/2.)[1]/4.
    return quad(lambda w:effect_limit(w)[1]/4.,w0,w1,epsabs=1.e-13)[0]


def normal(nodes=80):
    x,u=roots_hermitenorm(nodes)
    return x,u/np.sqrt(2.*np.pi)


def moments(cov,w):
    t=np.array([w,1.-w])
    r=np.array([-1.,1.])
    return t@cov@t,t@cov@r,r@cov@r


def risk(cov,w,beta,base,y,order=80):
    """Bivariate Gauss-Hermite and an independent variance-only derivative."""
    vals,vec=np.linalg.eigh(cov)
    if vals.min()< -1.e-11:
        raise ValueError('covariance')
    z,u=normal(order)
    errors=(vec*np.sqrt(np.maximum(vals,0.)))@np.stack(np.meshgrid(z,z)).reshape(2,-1)
    p,t=errors
    weights=(u[:,None]*u).ravel()
    eta=base+beta*(t-w*(t-p))
    risk=weights@(np.logaddexp(0.,eta)-y*eta)
    gain=beta*(weights@((expit(eta)-y)*(t-p)))
    var,cross,v=moments(cov,w)
    pr=expit(base+beta*np.sqrt(max(0.,var))*z)
    stein=beta**2*cross*(u@(pr*(1.-pr)))
    return dict(loss=risk,slope=gain,stein=stein,var=var,cross=cross,v=v)


def validate():
    out=[]
    for case,cov in [('beam',a.analytic([1.,1.])),('bmax',a.analytic([a.BEST,a.BEST])),
                     ('ring',a.ring(.63)),('mixture',.1*a.analytic([1.,1.])+.9*a.ring(.63)),
                     ('crossed',a.analytic([.3,9.]))]:
        for snr,beta,base,y in [(100.,-6.,-1.,.7),(25.,6.,0.,.04),(100.,2.,2.,1.)]:
            m=cov/snr**2
            for w in [0.,.5,1.,a.BOUND,1.5,1.85,2.]:
                info=risk(m,w,beta,base,y)
                def loss(t):
                    return risk(m,t,beta,base,y)['loss']
                step=1.e-4
                finite=(loss(w-step)-loss(w+step))/(2.*step)
                tail=risk(m,w+.5,beta,base,y)
                delta=info['loss']-tail['loss']
                np.testing.assert_allclose(info['slope'],[finite,info['stein']],atol=3.e-10,rtol=1.e-7)
                if w>=1. and delta>bound(w,w+.5,True)*(beta/snr)**2+1.e-10:
                    raise ArithmeticError('finite bound')
                out.append(dict(case=case,snr=snr,beta=beta,base=base,rate=y,w=w,**info,
                     finite=finite,difference=abs(info['slope']-finite),change=delta,
                     gaussian_limit=bound(w,w+.5,True)*(beta/snr)**2 if w>=1. else np.nan))
    return out


def certificate():
    """Check the tight sum-of-squares majorant at every sampled mode."""
    out=[]
    q=np.linspace(0.,20.,100001)
    p,t=a.mode(q).T
    r=t-p
    for w in [1.,a.BOUND,1.25,1.5,1.75,1.86,2.,2.5,3.,5.,10.]:
        c=2.*w-1.
        s,m=effect_limit(w)
        tau=2.*s/(1.-c*s)
        z=t-w*r
        sq=(np.sqrt(tau)*z+r/np.sqrt(tau))**2/4.
        exact=a.ring(1.-s)
        np.testing.assert_allclose(moments(exact,w)[1],m,atol=1.e-12)
        if sq.max()>m+1.e-12 or np.min(sq-np.maximum(z*r,0.))< -1.e-12:
            raise ArithmeticError('majorant')
        n=10000.
        lim=risk(exact/n**2,w,6.,0.,0.,40)['slope']*(n/6.)**2*4.
        np.testing.assert_allclose(lim,m,rtol=3.e-7)
        out.append(dict(w=w,q=1.-s,m=m,tau=tau,grid=np.max(z*r),square=sq.max(),asymptotic=lim,
                 slope=m/4.,general=bound(w,w+.5),normal=bound(w,w+.5,True)))
    return out


def failures():
    """A zero-covariance non-Gaussian mixture, then truncated Gaussian ratios."""
    out=[]
    x,y=a.ring(.5),a.ring(1.5)
    h1,h2=moments(x,1.)[1],moments(y,1.)[1]
    alpha=-h2/(h1-h2)
    for n in [8.,25.,100.]:
        b=-6.
        scale=(b/n)**2
        mix=alpha*x+(1.-alpha)*y
        g=risk(mix/n**2,1.,b,0.,.02)
        # Within each state the conditional errors are normal.
        val=alpha*risk(x/n**2,1.,b,0.,.02,128)['slope']
        val+=(1.-alpha)*risk(y/n**2,1.,b,0.,.02,128)['slope']
        out.append(dict(case='mixture',snr=n,beta=b,fraction=alpha,keep=1.,reference=g['slope'],
                    mean_ratio=0.,slope=val,bound=scale*effect_limit(1.)[1]/4.))
        m=a.analytic([2.,2.])/n**2
        # At b_cov = 2, peak and ratio errors are independent. E p = 1/2.
        sigma=np.sqrt(moments(m,1.)[2])
        z=np.log(1.12)/sigma
        from scipy.special import ndtr
        avg=-sigma*np.exp(-z*z*.5)/np.sqrt(2.*np.pi)/ndtr(z)
        out.append(dict(case='cut',snr=n,beta=b,fraction=1.,keep=ndtr(z),mean_ratio=avg,
                  reference=risk(m,1.,b,0.,.02)['slope'],slope=b*(.5-.02)*avg,
                  bound=scale*effect_limit(1.)[1]/4.))
    return out


def run():
    checks=validate()
    table=certificate()
    fail=failures()
    for topic,rows in [('derivative',checks),('certificate',table),('failures',fail)]:
        a.write(topic,rows)
    print('max derivative error',max(r['difference'] for r in checks))
    print(a.pd.DataFrame(table).head(6).round(7).to_string(index=False))
    print(a.pd.DataFrame(fail).to_string(index=False))


if __name__=='__main__':
    run()
