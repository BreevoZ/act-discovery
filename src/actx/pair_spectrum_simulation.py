"""Z32. Gaussian nuisance injection with known Fourier response and a shifting mask."""
import numpy as np
from scipy import fft
from . import pair_spectrum as s

N=480
SEED=451772
SLOPE=-.14
# Anisotropic transfer with residuals, intentionally approximate sky statistics.
TILES=48
WEIGHTS=32


def factors(n,dec):
    ell,vertical=s.cov.band_grid(n,dec)
    white=np.exp(-.5*(ell/8500.)**2)
    temp=7400.*np.exp(-.5*(ell/1250.)**2)/(1.+(ell/295.)**2)**.68+79.*white
    temp[0,0]=0.
    residual=56.*np.exp(-.5*(ell/3050.)**2)
    model=SLOPE*(1.+.12*vertical)*np.exp(-.5*(ell/1550.)**2)
    return temp,model,residual


def chart(phase,n=N):
    y,x=np.indices((n,n))
    # A different comb of missing pixels in every chart.
    return ((x+phase)%75-37)**2+((y+2*phase)%69-34)**2>10**2


def template(rng,mask,dec):
    n=len(mask)
    y,x=np.indices(mask.shape)
    co=np.cos(np.deg2rad(dec))
    out=np.zeros(mask.shape)
    for _ in range(10):
        i,j=rng.uniform(122,n-122,2)
        r=((x-i)*co)**2+(y-j)**2
        a=rng.normal(size=3)@s.a.al.TRACE
        for v,d in zip(a,[42.,63.,84.]):
            u=(r-6**2)/(d*d-6**2)
            band=np.searchsorted(s.a.al.BINS,u,side='right')
            good=mask&(band>=1)&(band<=5)
            ix=band[good]-1
            count=np.bincount(ix,minlength=5)
            if count.min()==0:
                raise ValueError('template hole')
            out[good]+=v*(s.a.al.FILTERS['broad']/count)[ix]
    np.testing.assert_allclose(out.sum(),0.,atol=5.e-12)
    return out/np.linalg.norm(out)


def expectation(w,temp,model,resid,dec):
    """Exact weighted covariance of the periodic field with specified transfer."""
    ix,wt=s.d.grid(len(w),len(w),dec)
    amp=abs(fft.rfft2(w,workers=1))**2
    power=amp.ravel()*wt/len(w)**2
    band=s.d.bins(ix,power)[:,:s.NB]
    truth=np.array([[temp**2,model*temp**2],
                     [model*temp**2,(model*temp)**2+resid**2]]).reshape(2,2,-1)@power
    return band,truth


def training(rng,dec,functions,tiles):
    n=2*(functions[0].shape[1]-1)
    total=0.
    weight=0.
    temp,model,resid=functions
    for j in range(tiles):
        z=fft.rfft2(rng.normal(size=(2,n,n)),workers=1)
        first=temp*z[0]
        sky=fft.irfft2(np.stack([first,model*first+resid*z[1]]),workers=1)
        win=s.cov.taper(chart(j,n))
        m=(win*win).sum()
        total+=s.cov.spectra(sky,win,dec)*m
        weight+=m
    return total/weight/s.density(n,dec)[...,None,None]


def experiment(seed=SEED,tiles=TILES,weights=WEIGHTS,draws=100000):
    dec=-13.
    temp,model,resid=factors(N,dec)
    rng=np.random.default_rng(seed)
    w=[]
    truth=[]
    for j in range(weights):
        u=template(rng,chart(17+j),dec)
        t,g=expectation(u,temp,model,resid,dec)
        w.append(t)
        truth.append(g)
    for label,v in [('variable',model),('constant',np.full_like(model,SLOPE)),
                    ('independent',np.zeros_like(model))]:
        exact=np.mean(truth,axis=0)
        if label!='variable':
            # Preserve the distribution of aperture weights in these controls.
            u=np.random.default_rng(seed)
            exact=np.mean([expectation(template(u,chart(17+j),dec),temp,v,resid,dec)[1]
                           for j in range(weights)],axis=0)
        trained=training(rng,dec,(temp,v,resid),tiles)
        pred=np.einsum('db,dbij->ij',np.mean(w,axis=0),trained)
        gt=exact[0,1]/exact[0,0]
        gp=pred[0,1]/pred[0,0]
        q=np.array([-gp,1.])
        expected=np.sqrt(q@exact@q)
        forecast=np.sqrt(q@pred@q)
        # Draw exact weighted field integrals after constructing the analytic covariance.
        noise=rng.multivariate_normal([0.,0.],exact,size=draws)
        for mode,f in [('only_y',0.),('both',-1.),('T_only',-1.)]:
            shift=np.array([f*np.sqrt(exact[0,0]),expected*(mode!='T_only')])
            x=noise+shift
            residual=x@q/expected
            yield 'injection',dict(model=label,signal=mode,seed=seed,tiles=tiles,weights=weights,
                    draws=draws,true_gain=gt,trained_gain=gp,temperature_ratio=np.sqrt(pred[0,0]/exact[0,0]),
                    difference_ratio=np.sqrt(pred[1,1]/exact[1,1]),residual_ratio=forecast/expected,
                    input_y=shift[1]/expected,input_t=f,expected=shift@q/expected,
                    recovered=residual.mean(),dispersion=residual.std(ddof=1),
                    interval=np.mean(abs(residual-shift@q/expected)<=1.96*forecast/expected))


if __name__=='__main__':
    result=s.save('pair_angle',['injection'],experiment())
    print(result['injection'].to_string(index=False))
