"""Analytic Gaussian-mixture injections for beam, translation and shape stress tests."""
import numpy as np
import pandas as pd
from scipy.optimize import nnls
from .ellipticity import beam_sigma,e2_response
from .measure import read_sample,load,R,annulus
from .geometry import modes
from .inference import weight,phase
from .dipole import external_weight
from .sky_noise import filters,polynomials,correct
from .fetch import ROOT,DERIVED

SCALES=np.array([.05,.1,.2,.35,.6,1.,1.8])


def proxy(a):
    return a.M500.to_numpy()/30*(.3*(1+a.BEST_Z.to_numpy())**3+.7)


def fit(a,c):
    """Fit only the observed stack monopole, never the odd residuals."""
    s=beam_sigma(a)
    var=SCALES[None,None,:]**2+s[:,None,None]**2
    model=np.exp(-R[None,:,None]**2/(2*var))*SCALES**2/var*proxy(a)[:,None,None]
    b=np.average(model,axis=0,weights=weight(a))
    x=np.average(c[:,:,0].real,axis=0,weights=weight(a))
    bg=R>=1.5
    x-=np.average(x[bg],weights=R[bg])
    b-=np.average(b[bg],weights=R[bg],axis=0)
    f,_=nnls(b,x)
    return f,x,b@f


def gaussian_mix(a,amplitude,ell,delta,outer_delta=0,orient=None,width=1.,maximum=4):
    """Exact circular Gaussian blur of shifted, sheared radial Gaussian components.

    ell = (a-b)/(a+b). Shifts in units of R500. outer_delta adds a separate
    location to broad components, creating a deliberately nonconcentric halo.
    """
    p=phase(a,'ELLIPTICITY') if orient is None else orient
    axis=np.exp(-.5j*np.angle(p))
    s2=beam_sigma(a)**2
    norm=proxy(a)
    rel=np.broadcast_to(delta,len(a))*axis
    out=np.broadcast_to(outer_delta,len(a))*axis
    pos=R[:,None]*np.exp(1j*np.arange(64)*(2*np.pi/64))
    result=[]
    for start in range(0,len(a),48):
        k=slice(start,start+48)
        grid=pos*axis[k,None,None]
        im=np.zeros(grid.shape)
        for r,h in zip(SCALES,amplitude):
            if h==0:
                continue
            u2=(width*r*(1+ell))**2
            v2=(width*r*(1-ell))**2
            x2=u2+s2[k]
            y2=v2+s2[k]
            x=grid-rel[k,None,None]-(out[k,None,None] if r>=.35 else 0)
            gain=h*norm[k]*np.sqrt(u2*v2/(x2*y2))
            im+=gain[:,None,None]*np.exp(-.5*(x.real**2/x2[:,None,None]+x.imag**2/y2[:,None,None]))
        result.append(modes(im,maximum))
    return np.concatenate(result)


def measure(a,c):
    p=phase(a,'SLOSH')
    q=phase(a,'ELLIPTICITY')
    w=weight(a)
    h=filters(c)
    t=polynomials(h)
    coef=annulus(c)
    avg=lambda y:np.average(y,weights=w)
    row=dict(E1=avg((coef[:,1]*p.conj()).real),E2=avg((coef[:,2]*q.conj()).real),
             inner=avg((h[:,0]*p.conj()).real)/avg(h[:,1].real),
             outer=avg((h[:,3]*p.conj()).real)/avg(h[:,4].real))
    for label,den,order in [('scalar','ds',2),('tensor','dt',3)]:
        wk=external_weight(a,order)*a.SLOSH.to_numpy()
        row[label]=np.average((t[label]*p.conj()).real,weights=wk)
        row[label+'_shift']=row[label]/np.average(t[den],weights=wk)
    z,apparent,resp=e2_response(c,(0,1.3),beam_sigma(a))
    row['ell_unadjusted']=avg((z*q.conj()).real)/avg(apparent)
    row['ell_corrected']=avg((z*q.conj()).real)/avg(resp)
    return row


def noise_checks(a,c,tag,nreps=512):
    """Draw independently from each target's offset sky, respecting its actual phase.

    This is a pipeline stress test. It omits correlated target foregrounds,
    spatial dependence and population variation and cannot supply detection p-values.
    """
    data=np.load(DERIVED/'offsets.npz')
    assert np.array_equal(a.DETUID,data['detuid'])
    h=filters(c)
    noise=data['h']
    ok=data['ok']
    perm=np.argsort(~ok,axis=0)
    rng=np.random.default_rng(15057)
    p=phase(a,'SLOSH').conj()
    w2=external_weight(a,2)*a.SLOSH.to_numpy()
    w3=external_weight(a,3)*a.SLOSH.to_numpy()
    val=lambda k,t:np.average((t[k]*p).real,axis=-1,weights=w2 if k=='scalar' else w3)
    pure=polynomials(h)
    # Model additive noise using a fixed bank of 24 neighboring apertures.
    # Bias corrections are evaluated by independent test functions in sky_noise.
    rows=[]
    for k in ['scalar','tensor']:
        sums=[]
        for j in range(0,nreps,64):
            b=rng.integers(ok.sum(axis=0),size=(min(nreps-j,64),len(a)))
            ix=perm[b,np.arange(len(a))]
            g=h+noise[ix,np.arange(len(a))]
            sums.extend(val(k,polynomials(g)))
        sums=np.array(sums)
        rows.append(dict(model=tag,term=k,n=nreps,truth=val(k,pure),mean=sums.mean(),
                         sd=sums.std(ddof=1),lo=np.quantile(sums,.025),hi=np.quantile(sums,.975)))
    return rows


def main():
    df=read_sample()
    c=load('y',df)
    amp,profile,model=fit(df,c)
    pd.DataFrame({'sigma':SCALES,'amplitude':amp}).to_csv(ROOT/'results/injection_basis.csv',index=False)
    pd.DataFrame({'r':R,'stack':profile,'fitted':model}).to_csv(ROOT/'results/injection_profile.csv',index=False)
    p=phase(df,'SLOSH')
    q=phase(df,'ELLIPTICITY')
    rng=np.random.default_rng(44291)
    isotropic=np.exp(2j*np.pi*rng.random(len(df)))
    rows=[dict(model='observed',**measure(df,c))]
    noise=[]
    def add(label,e,d,od=0,axes=q,with_noise=False):
        y=gaussian_mix(df,amp,e,d,od,axes)
        rows.append(dict(model=label,**measure(df,y)))
        print(label,round(rows[-1]['E1'],3),round(rows[-1]['scalar'],3),round(rows[-1]['tensor'],2),flush=True)
        if with_noise:
            noise.extend(noise_checks(df,y,label))
    for e in (.0,.055,.15):
        for offset in (0,.02,.05,.1,.2,.4):
            add(f'ell{e:.3f}_offset{offset:.2f}',e,offset*p,with_noise=e==.055 and offset in (.02,.1))
    add('parallel_axes',.15,.02*p,axes=p**2)
    add('random_shift',.055,.10*isotropic)
    add('moving_center',.055,.01*p,.08*p,with_noise=True)
    add('strong_moving_center',.055,.01*p,.16*p)
    add('large_tail',.055,.4*p*(rng.random(len(df))<.08),with_noise=True)
    for dx in [.2,.3,.4,.5,.6,.8,1.]:
        # Every object in this component is rigidly translated. Mixtures with
        # a centered population can be made by linearly mixing the expectation.
        add('rigid_tail_'+str(dx),.055,dx*p)
    pd.DataFrame(rows).to_csv(ROOT/'results/injections.csv',index=False,float_format='%.9g')
    pd.DataFrame(noise).to_csv(ROOT/'results/injection_noise.csv',index=False,float_format='%.9g')


if __name__=='__main__':
    main()
