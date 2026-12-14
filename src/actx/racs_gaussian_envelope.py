"""Z114. Sharp joint limits on power of the ratio and variance-minimizing weight."""
import numpy as np
from scipy.optimize import brentq
from scipy.spatial import ConvexHull
from scipy.special import lambertw
from . import racs_gaussian as a


def line(s):
    """A single spatial frequency with s = 1 - k^T S k."""
    u=np.asarray(s)
    if (u>1.).any() or not np.isfinite(u).all():
        raise ValueError('frequency')
    return 16.*np.exp(u-1.)*u*u,8.*np.exp(u-1.)*u*(1.-u)


TOUCH=brentq(lambda s:1.-s-s*s+s*s*np.exp(s-1.),-2.,-1.5,xtol=1.e-15)
V0,H0=line(TOUCH)


def envelope(v):
    """Lower and upper attainable covariance at fixed v including the endpoints."""
    x=np.asarray(v)
    if (x<0.).any() or (x>16.).any() or not np.isfinite(x).all():
        raise ValueError('variance outside stationary support')
    z=np.sqrt(np.e*x)/8.
    pos=np.minimum(1.,2.*lambertw(z).real)
    neg=2.*lambertw(-np.sqrt(np.e*np.minimum(x,V0))/8.).real
    lo=np.where(x<=V0,line(neg)[1],H0*(16.-x)/(16.-V0))
    return lo,line(pos)[1]


def ceiling(weight):
    if weight<1. or not np.isfinite(weight):
        raise ValueError('upper branch')
    return line(1./(2.*weight-1.))[0]


def discrete(power,v):
    """Optimize nonnegative weights for a discretized spectrum by intersecting its hull."""
    p,t=a.mode(np.asarray(power)).T
    r=t-p
    vertices=np.stack([r*r,p*r],axis=1)
    coeff=ConvexHull(vertices).equations
    def solve(x):
        u,w,b=coeff.T
        # Intersection of the equality v=x and the supporting half-spaces.
        z=-b-x*u
        lower=w< -1.e-13
        upper=w>1.e-13
        if (z[~(lower|upper)]< -1.e-11).any():
            raise ValueError('missing support')
        bot=np.max(z[lower]/w[lower])
        top=np.min(z[upper]/w[upper])
        if bot>top+1.e-9:
            raise ValueError('absent variance')
        return bot,top
    return np.array([solve(x) for x in np.atleast_1d(v)])


def verify():
    vv=np.unique(np.r_[np.linspace(.001,15.999,161),V0,1.e-5,1.e-4,.01,.1,1.,2.,3.])
    lower,upper=envelope(vv)
    lo,hi=discrete(np.linspace(0.,4.,65537),vv).T
    if (np.min(lo-lower)<-1.e-9 or np.min(upper-hi)<-1.e-9 or
        max(max(lo-lower),max(upper-hi))>1.e-5):
        raise ArithmeticError('discrete spectrum')
    out=[dict(v=x,lo=l,hi=h,polygon_lo=p,polygon_hi=q,err_lo=p-l,err_hi=h-q)
         for x,l,h,p,q in zip(vv,lower,upper,lo,hi,strict=True)]
    print('contact',TOUCH,V0,H0,'max hull errors',max(lo-lower),max(upper-hi))
    return out


def trials():
    rng=np.random.default_rng(447092)
    out=[]
    for tag in ['broad','node','fine','high']:
        q={'broad':lambda:rng.uniform(0.,5.,(4096,8)),
           'node':lambda:1.+rng.uniform(-1.e-5,1.e-5,(4096,8)),
           'fine':lambda:rng.uniform(0.,1.,(4096,8)),
           'high':lambda:1.+rng.exponential(3.,(4096,8))}[tag]()
        power=rng.dirichlet(np.full(8,.5),len(q))
        p,t=np.moveaxis(a.mode(q),-1,0)
        v=np.sum(power*(t-p)**2,axis=1)
        h=np.sum(power*p*(t-p),axis=1)
        lo,hi=envelope(v)
        slack=np.minimum(h-lo,hi-h)
        if slack.min()< -1.e-12:
            raise ArithmeticError(tag)
        peak=np.sum(power*p*p,axis=1)
        total=np.sum(power*t*t,axis=1)
        cross=np.sum(power*t*p,axis=1)
        raw=peak+total-2.*cross
        out.append(dict(case=tag,n=len(v),low=v.min(),high=v.max(),minimum=slack.min(),
                    naive_maxerror=np.max(abs(raw/v-1.)),minweight=np.min(1.+h/v),
                    maxweight=np.max(1.+h/v)))
    return out


def sampling():
    tab=a.pd.read_csv(a.ROOT/'results/racs_gaussian_sampling.csv')
    v=tab.peak.values+tab.total.values-2.*tab.cross.values
    h=tab.cross.values-tab.peak.values
    lo,hi=envelope(np.clip(v,0.,16.))
    bad=(v< -1.e-9)|(v>16.+1.e-9)|(h<lo-1.e-9)|(h>hi+1.e-9)
    return [dict(shape=row['shape'],b=row['b'],case=row['case'],v=v[i],h=h[i],
                 bad=int(bad[i]),above=int(row['weight']>a.BOUND+1.e-9))
            for i,row in tab.iterrows()]


def run():
    a.write('hull',verify())
    mix=trials()
    print(a.pd.DataFrame(mix).to_string(index=False))
    a.write('spectra',mix)
    rows=sampling()
    print(a.pd.DataFrame(rows).groupby('case')[['bad','above']].sum().to_string())
    a.write('violations',rows)
    fit=a.pd.read_csv(a.ROOT/'results/racs_peak_transfer_fits.csv')
    ref=fit.loc[(fit.job==-1)&(fit.model=='wide'),'low'].item()
    values=[]
    for w in [1.,a.BOUND,1.25,1.5,1.75,ref,2.,3.,5.]:
        v=ceiling(w)
        values.append(dict(weight=w,v=v,q=1.-1./(2.*w-1.),rms=np.sqrt(v),
             **{'snr'+str(n):np.sqrt(v)/n for n in [25,50,80,100,200,400]}))
    a.write('ceiling',values)
    print('northern reference',values[5])


if __name__=='__main__':
    run()
