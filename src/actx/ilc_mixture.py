"""Z3a. Finite-band ILC mixtures with controlled leakage, weighting and injections."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass,asdict
import numpy as np
import pandas as pd
from .ilc_test import fit,error,OUT
from .ilc_bounds import conditional,ratio

# Illustrative channel vectors for a signal, a thermal decrement, and rising dust emission.
b=np.ones(5)
a=np.array([-4.35,-4.1,-2.7,-2.45,.12])
dust=np.array([.15,.24,.68,.83,2.6])
noise=np.array([3.,3.5,2.8,3.,8.])
angular=np.array([1.1,.9,-.8,-1.2,.3])
mix=np.stack([b,a],axis=-1)
N_PATCH=48
REPEATS=192
EPS=1.e-4


@dataclass(frozen=True)
class Case:
    name:str
    modes:int=128
    overlap:bool=True
    depth:bool=True
    covariance:str='external'
    gain:float=0.
    selection:float=0.
    shift:float=0.


CASES=[
    Case('ideal',overlap=False,depth=False,covariance='population'),
    Case('overlap',depth=False,covariance='population'),
    Case('depth',covariance='population'),
    Case('external'),
    Case('same',covariance='same'),
    Case('short',modes=24,covariance='same'),
    Case('long',modes=512,covariance='same'),
    Case('short_external',modes=24),
    Case('gain',gain=.03),
    Case('rare',selection=2.),
    Case('mismatch',shift=1.),
]



def ilc(C,shift=0.):
    """Input [patch,filter,channel,channel]. Return 3 row weights on the channels."""
    z=np.linalg.solve(C,np.broadcast_to(mix,C.shape[:-1]+(2,)))
    m=mix.T@z
    B=z[...,0]/m[...,0,0,None]
    Y=z[...,1]/m[...,1,1,None]
    T=(z@np.linalg.inv(m))[...,0]
    if shift:
        # Change the covariance used for Y only, e.g. extra variance of dust amplitude.
        zz=np.linalg.solve(C+shift*np.outer(dust,dust),np.broadcast_to(a,C.shape[:-1])[...,None])[...,0]
        Y=zz/((zz*a).sum(axis=-1,keepdims=True))
    return np.stack([B,Y,T],axis=-2)


def kernel(t):
    # Two filters, after identical synthesis. Power partition of unity.
    h=.5+.5*np.cos(.5*np.pi*(t+1.))
    return np.stack([h,1.-h],axis=-1)


def design(case,depth,t):
    """Mixing of eight independent Gaussian components. Shape [patch,modes,8,5]."""
    n,m=len(depth),len(t)
    base=np.empty((n,m,8,5))
    gain=b+case.gain*np.array([1.,.9,-.95,-1.,.5])
    base[:,:,0]=np.exp(-.62*t)[None,:,None]*gain
    base[:,:,1]=.28*a+.09*dust
    base[:,:,2]=.35*np.exp(.2*depth)[:,None,None]*dust
    std=noise*np.exp(.35*depth[:,None,None]+(.3*t[None,:,None]+.22*depth[:,None,None])*angular)
    base[:,:,3:]=std[:,:,None,:]*np.eye(5)
    return base,gain


def cov(samples,k):
    v=samples.reshape(len(samples),len(k),-1,5)
    m=(v.swapaxes(-2,-1)@v).reshape(len(v),len(k),25)
    return ((k.T@m)/k.sum(axis=0)[:,None]).reshape(len(v),len(k.T),5,5)


def response(sky,k,case,C=None):
    if C is None:
        C=cov(sky,k)
    w=ilc(C,case.shift)
    u=(k@w.reshape(len(w),2,-1)).reshape(len(w),len(k),3,5)
    return (u@sky[...,None])[...,0],u


def covariance(M):
    x=M.reshape(-1,3)
    return x.T@x/len(x)


def coefficients(C):
    # ilc_test also normally reports two auxiliary products, pad with duplicates.
    order=[0,1,2,1,1]
    return fit(C[np.ix_(order,order)])


def replicate(case,rng):
    d=rng.uniform(-1.,1.,N_PATCH) if case.depth else np.zeros(N_PATCH)
    t=2.*(np.arange(case.modes)+.5)/case.modes-1. if case.overlap else np.zeros(case.modes)
    h=kernel(t)
    mix_sky,gain=design(case,d,t)
    def draw():
        u=rng.standard_normal(mix_sky.shape[:-1])
        s=u[:,:,0]*np.exp(-.62*t)
        return np.einsum('ijk,ijkl->ijl',u,mix_sky),s
    sky,s=draw()
    C=None
    if case.covariance=='external':
        C=cov(draw()[0],h)
    elif case.covariance=='population':
        C=cov(mix_sky,h)
    elif case.covariance!='same':
        raise ValueError(case.covariance)
    y,w=response(sky,h,case,C)
    cuts=N_PATCH//2
    idx=slice(cuts,None)
    V=covariance(y[idx])
    f=coefficients(covariance(y[:cuts]))
    p=float(f['p'])
    q=float(f['q'])
    g=float(f['gamma'])
    e=error(V,p,g)
    # Injection weights differ from map calibration and can favor particular scales/depths.
    z=rng.standard_normal(s.shape)*np.exp(case.selection*(-d[:,None]+t[None,:])*.5)
    u=z[idx]/(z[idx]**2).sum()
    def derivative(direction):
        fixed=(w[idx]@direction)
        avg=np.einsum('ij,ijk->k',u*z[idx],fixed)
        delta=z[:,:,None]*direction*EPS
        plus=response(sky+delta,h,case,C)[0]
        minus=response(sky-delta,h,case,C)[0]
        measured=np.einsum('ij,ijk->k',u,(plus[idx]-minus[idx])/(2.*EPS))
        return avg,measured
    known,test=derivative(gain)
    true_th,test_th=derivative(a)
    if C is not None:
        np.testing.assert_allclose(known,test,atol=2.e-10)
        np.testing.assert_allclose(true_th,test_th,atol=2.e-10)
    proj=np.einsum('ij,ijk->k',s[idx],y[idx])/(s[idx]**2).sum()
    # Ratio here uses the actual injection response, normalized to B.
    if np.linalg.cond(V)<1.e11:
        c=test/test[0]
        R=ratio(c[1],conditional(V,0,c,1))
        r0=ratio(0.,conditional(V,0,np.ones(3),1))
    else:
        R=r0=np.nan
    return [p,q,f['p_cov'],f['q_cov'],np.sqrt(max(0.,e)/V[0,0]),
            known[1],test[1],test[0],test[2],true_th[0],test_th[0],test_th[2],
            proj[0],proj[1],proj[2],R,r0]


COLUMNS=['p_fit','q_fit','p_cov','q_cov','rms_fraction','q_fixed','q_injected','B_injected',
         'T_injected','p_fixed','p_injected','T_thermal','B_sky','q_sky','T_sky','R','R_zero']


def run(case):
    rng=np.random.default_rng(908532)
    a=pd.DataFrame([replicate(case,rng) for _ in range(REPEATS)],columns=COLUMNS)
    a['q_error']=a.q_fit-a.q_injected
    a['p_error']=a.p_fit-a.p_injected
    a['fixed_error']=a.q_fit-a.q_fixed
    a['cov_error']=a.q_cov-a.q_injected
    out=[]
    for k in a:
        v=a[k].dropna().to_numpy()
        if len(v):
            q=np.quantile(v,[.025,.5,.975])
            out.append(dict(**asdict(case),metric=k,draws=len(v),mean=v.mean(),sd=v.std(ddof=1),
                            rms=np.sqrt(np.mean(v*v)),lo=q[0],median=q[1],hi=q[2]))
    return out


def counterexample():
    # Fixed weights in a three-component sky (Y noise, T noise, blackbody).
    # Blackbody amplitude is arbitrarily small compared with the two noises.
    p,g=-3.,.1
    ans=[]
    for s in [.1,.01,.001,.0001]:
        # Matrix of responses of B, Y, T to unit noise components and blackbody.
        M=np.array([[p,g,1.],[1.,0.,0.],[0.,1.,1.]])
        V=(M*np.array([1.,1.,s*s]))@M.T
        t=coefficients(V)
        e=error(V,t['p'],t['gamma'])
        r=ratio(0.,conditional(V,0,M[:,2],1))
        ans.append(dict(sigma=s,q_true=0.,p=t['p'],gamma=t['gamma'],q=float(t['q']),
                   residual=e/V[0,0],R_zero=r))
    return pd.DataFrame(ans)


def main():
    with ThreadPoolExecutor(max_workers=4) as pool:
        a=pd.DataFrame([row for runrows in pool.map(run,CASES) for row in runrows])
    a.to_csv(OUT/'ilc_mixture.csv',index=False,float_format='%.12g')
    c=counterexample()
    c.to_csv(OUT/'ilc_counter.csv',index=False,float_format='%.12g')
    f=a.pivot(index='name',columns='metric',values='mean')
    print(f[['q_fit','q_fixed','q_injected','B_injected','T_injected','q_error','q_sky','rms_fraction','R']].round(5).to_string())
    print(c.to_string(index=False))


if __name__=='__main__':
    main()

