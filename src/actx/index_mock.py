"""P calibration. Compare common-direction rejection to a known null and a curved scalar."""
import numpy as np
import pandas as pd
from scipy.stats import chi2
from .index_test import split,estimate,orthogonal,minimum
from .member_maps import inputs
from .fetch import ROOT,DERIVED


def random_minimum(mu,C,true,seed,draws=20000,step=720):
    """Approximate grid search for simulation only. Include true axis to upper-bound null rejection."""
    A=np.random.default_rng(seed).multivariate_normal(mu.ravel(),C,draws).reshape(-1,2,2)
    phi=np.r_[np.deg2rad(true),np.arange(step)*(np.pi/step)]
    V=split(mu,C,phi)[1]
    inv=np.linalg.inv(V)
    v=orthogonal(phi)
    minima=[]
    for j in range(0,len(A),250):
        delta=A[j:j+250]@v.T
        a,b=delta[:,0],delta[:,1]
        d=a*a*inv[:,0,0]+2*a*b*inv[:,0,1]+b*b*inv[:,1,1]
        minima.append(d.min(axis=1))
    scores=np.concatenate(minima)
    return dict(draws=draws,freq_conservative=np.mean(scores>chi2.ppf(.95,2)),
                freq_regular=np.mean(scores>chi2.ppf(.95,1)),median=np.median(scores),q95=np.quantile(scores,.95))


def sample():
    a,_,_=inputs()
    with np.load(DERIVED/'member_primary.npz') as h:
        k=h['index']
        np.testing.assert_equal(a.id.values[k],h['ids'])
    return a.iloc[k].reset_index(drop=True)


def curved(a):
    """Both maps depend ONLY on a single common optical index but are nonlinear."""
    x=a[['logM','logN']].values
    # Exact same combined log index. Normalize at a reference halo.
    z=.65*(x[:,0]-.14)+.35*(x[:,1]-1.08)
    out=[]
    for power in [1.,1.5,2.,3.,4.]:
        m=10**z
        y=np.stack([.5*m**power,.012*m],axis=1)
        fit=estimate(a,x,y)
        b=fit['B']
        theta=np.rad2deg(np.arctan2(b[:,1],b[:,0]))
        out.append(dict(power=power,y1=b[0,0],y2=b[0,1],k1=b[1,0],k2=b[1,1],
                        y_angle=theta[0],k_angle=theta[1],difference=theta[1]-theta[0],
                        true_angle=np.rad2deg(np.arctan2(.35,.65))))
    return pd.DataFrame(out)


def run():
    rng=np.random.default_rng(6651)
    F=rng.normal(size=(4,6))
    R=F@F.T
    scale=np.array([.16,.11,.009,.006])/np.sqrt(np.diag(R))
    C=.45*(scale[:,None]*scale[None,:]*R)+.55*np.diag([.16**2,.11**2,.009**2,.006**2])
    out=[]
    for j,(tag,amp,angles) in enumerate([('zero',[0.,0.],[0,0]),('weak',[.15,.005],[25,25]),
            ('pressure_only',[2.6,0.],[30,30]),('strong',[2.6,.035],[30,30]),
            ('vertical',[2.6,.035],[90,90]),('different',[2.6,.035],[15,68])]):
        theta=np.deg2rad(angles)
        mu=np.array(amp)[:,None]*np.stack([np.cos(theta),np.sin(theta)],axis=1)
        out.append(dict(case=tag,**random_minimum(mu,C,angles[0],9128+j)))
    result=pd.DataFrame(out)
    print(result.round(5).to_string(index=False),flush=True)
    result.to_csv(ROOT/'results/index_mock.csv',index=False,float_format='%.11g')
    truth=curved(sample())
    print(truth.round(5).to_string(index=False))
    truth.to_csv(ROOT/'results/index_curve.csv',index=False,float_format='%.11g')


if __name__=='__main__':
    run()
