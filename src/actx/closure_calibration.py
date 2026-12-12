"""Signal and failure modes for the imaginary bispectrum, using only mocks and offset skies."""
import numpy as np
import pandas as pd
from .closure import K,plane,weights,MMAX,spin1,product
from .measure import read_sample,load
from .inject import gaussian_mix,fit
from .dipole import external_weight
from .inference import phase
from .fetch import DERIVED,ROOT


def skies(a):
    old=np.load(DERIVED/'closure_sky.npz')
    assert np.array_equal(old['detuid'],a.DETUID) and np.array_equal(old['k'],K)
    return old['g'],old['ok']


def terms(a):
    return external_weight(a,3)*a.SLOSH.values,phase(a,'SLOSH')


def component(f,a):
    w,p=terms(a)
    return np.average((product(f)*p.conj()[:,None]).real,weights=w,axis=0)


def simulated(a,amp,delta,outer=0,width=1.,ell=.055):
    p=phase(a,'SLOSH')
    a0=gaussian_mix(a,amp,ell,delta*p,outer*p,width=width,maximum=MMAX)
    return plane(a0)


def noise_prediction(a,f,g,ok,save=True):
    """Leave each injected sky out of that object's estimate of noise contractions."""
    w,p=terms(a)
    _,j,t=weights()
    raw=[]
    corr=[]
    for start in range(0,len(a),50):
        u=slice(start,start+50)
        z=g[:,u].astype(complex)
        v=f[u]+z
        keep=ok[:,u,None,None]
        x,y=v[:,:,j],v[:,:,t].conj()
        b,c=z[:,:,j],z[:,:,t].conj()
        def omit(h):
            return (np.sum(np.where(keep,h,0),axis=0)-h)/(keep.sum(axis=0)-1)
        adj=spin1((x*x*y-y*omit(b*b)-2*x*omit(b*c)-omit(b*b*c)).imag)
        raw.append(product(v))
        corr.append(adj)
    results={}
    for name,seq in [('raw',raw),('corrected',corr)]:
        h=np.concatenate(seq,axis=1)
        h=np.where(ok[:,:,None],(h*p[None,:,None].conj()).real,np.nan)
        results['mean_'+name]=np.average(np.nanmean(h,axis=0),weights=w,axis=0)
        var=np.nanvar(h,axis=0,ddof=1)
        results['sigma_'+name]=np.sqrt((w**2)@var)/w.sum()
        # For a specified three-frequency average include cross-frequency covariance.
        if save:
            np.savez(DERIVED/('closure_cal_'+name+'.npz'),v=h,w=w)
        else:
            results['variances_'+name]=var
    return results


def main():
    a=read_sample()
    amp,_,_=fit(a,load('y',a))
    g,ok=skies(a)
    use=ok.sum(axis=0)>=8
    b=a[use]
    g,ok=g[:,use],ok[:,use]
    baseline=simulated(b,amp,.01,.08)
    values={'k':K,'moving':component(baseline,b)}
    values.update(noise_prediction(b,baseline,g,ok))
    print('Finished noise propagation',flush=True)
    for dx in [.02,.1,.2,.4,.6]:
        values[f'offset_{dx}']=component(simulated(b,amp,dx),b)
    for width in [.6,1.7]:
        for dx in [.2,.45]:
            values[f'width_{width}_dx{dx}']=component(simulated(b,amp,dx,width=width),b)
    tab=pd.DataFrame(values)
    tab.to_csv(ROOT/'results/closure_calibration.csv',index=False,float_format='%.10g')
    print(tab.round(4).to_string(index=False),flush=True)


if __name__=='__main__':
    main()
