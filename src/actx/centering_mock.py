"""Photon and centering bias simulations for D. No target X-ray–y alignment is used."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve
from .aperture import radial
from .empirical import radial_profile,target
from .psf_response import GRID
from .fetch import ROOT
from .photons import FWHM

SIGMA_X=np.array([.045,.13,.32,.67])
FLUX=np.array([.12,.30,.39,.19])
PIX=.01
MID=220


@lru_cache(maxsize=16)
def y_grid(theta,ell):
    """Exact forward elliptical Gaussian mixture on a 0.01 R500 grid, convolved with the filters."""
    xy=(np.arange(2*MID+1)-MID)*PIX
    x,y=np.meshgrid(xy,xy)
    r=np.hypot(x,y)
    sigma=np.sqrt((1.6/FWHM)**2+.5**2*(1+.75)/12)/theta
    profile=pd.read_csv(ROOT/'results/injection_basis.csv')
    model=np.zeros_like(x)
    for width,amp in zip(profile.sigma,profile.amplitude):
        a,b=(width*(1+ell))**2,(width*(1-ell))**2
        v,u=a+sigma**2,b+sigma**2
        model+=amp*np.sqrt(a*b/(v*u))*np.exp(-.5*(x*x/v+y*y/u))
    q,t,z=radial(r)
    filt=[2*q*np.exp(2j*np.arctan2(y,x)),t+sigma**2*z]
    # Even kernels imply convolution and nonconjugated correlation agree.
    return [fftconvolve(model,v,mode='same')*PIX**2 for v in filt]


def sample_y(theta,ell,d):
    coords=np.stack((MID+d.imag/PIX,MID+d.real/PIX))
    return tuple(map_coordinates(v,coords,order=1) for v in y_grid(theta,ell))


def add(v,j,n):
    return np.bincount(j,weights=v,minlength=n)


def cadd(v,j,n):
    return add(v.real,j,n)+1j*add(v.imag,j,n)


def centers(x,j,n):
    """Iterated centroid, a stress model distinct from any eROSITA fitting pipeline."""
    d=np.zeros(n,dtype=complex)
    for k in range(8):
        w=np.exp(-.5*(abs(x-d[j])/.2)**2)
        d=cadd(w*x,j,n)/np.maximum(add(w,j,n),1.e-20)
    return d*np.minimum(1,.35/np.maximum(abs(d),1.e-12))


def simulate_photons(rng,n,count,theta,e,sigma,prob,bg):
    """Poisson source plus uniform background. Radius 2.4 covers all retained offsets."""
    ns=rng.poisson(count,n)
    nb=rng.poisson(bg*np.pi*2.4**2,n)
    js=np.repeat(np.arange(n),ns)
    jb=np.repeat(np.arange(n),nb)
    w=rng.choice(SIGMA_X,size=len(js),p=FLUX)
    s=rng.choice(sigma,size=len(js),p=prob)/(theta*60.)
    vx=(w*(1+e))**2+s**2
    vy=(w*(1-e))**2+s**2
    source=np.sqrt(vx)*rng.normal(size=len(js))+1j*np.sqrt(vy)*rng.normal(size=len(js))
    background=2.4*np.sqrt(rng.random(len(jb)))*np.exp(2j*np.pi*rng.random(len(jb)))
    return np.r_[source,background],np.r_[js,jb]


def evaluate(z,j,n,cen,theta,ell_y,beam,sky):
    y,v=sample_y(theta,ell_y,cen)
    zz=z-cen[j]
    r=abs(zz)
    ok=r<2.
    idx=j[ok]
    r=r[ok]
    q,t,u=radial(r)
    spin=2*q*np.exp(2j*np.angle(zz[ok]))
    x=cadd(spin,idx,n)
    a=abs(x)**2-add(abs(spin)**2,idx,n)
    out=dict(A=a,raw=abs(x)**2,ry=v,y=y.real,offset=abs(cen),count=add((r<=1.).astype(float),idx,n))
    for key,b in [('emp',np.interp(r,GRID,beam)-(r>=1.6)*sky),('gauss',u*(.5/(FWHM*theta))**2)]:
        k=t+b
        response=add(k,idx,n)
        same=cadd(k*spin.conj(),idx,n)
        B=response*x.conj()-same
        out['num_'+key]=(y*B).real
        out['raw_'+key]=(y*response*x.conj()).real
        out['cross_'+key]=(y*B).imag
        out['den_'+key]=v*a
    return out


def run(spec):
    number,theta,count,e,ratio,nrep=spec
    rng=np.random.default_rng(54731+number)
    psf=pd.read_csv(ROOT/'results/psf_mixture.csv')
    psf=psf[psf['sample']=='catalog']
    beam=radial_profile(theta)
    sky=target(beam)[1]
    bg=.0064*150*theta**2
    samples={name:[] for name in ['fixed','measured','independent']}
    for j in range(0,nrep,192):
        n=min(192,nrep-j)
        x,idx=simulate_photons(rng,n,count,theta,e,psf.sigma_arcsec.values,psf.fraction.values,bg)
        cen=centers(x,idx,n)
        # Shuffle centering error across independent realizations of identical clusters.
        for key,d in [('fixed',np.zeros(n,complex)),('measured',cen),('independent',np.roll(cen,1))]:
            ans=evaluate(x,idx,n,d,theta,e*ratio,beam[:,0],sky[0])
            samples[key].append(pd.DataFrame(ans))
    out=[]
    for label,parts in samples.items():
        data=pd.concat(parts,ignore_index=True)
        net=data['count'].values-bg*np.pi
        for mode in ['all','selected','count_weighted']:
            ww={'all':np.ones(len(data)),'selected':net>=50,
                'count_weighted':(net>=50)*np.minimum(np.maximum(net,50)/100,4.)**.5/np.maximum(net,50)**2}[mode]
            for ps in ['emp','gauss']:
                x=data['num_'+ps].values*ww
                den=data['den_'+ps].values*ww
                alpha=x.sum()/den.sum()
                se=np.sqrt(np.sum((x-alpha*den)**2))/abs(den.sum())
                raw=(ww@data['raw_'+ps].values)/(ww@(data.ry.values*data.raw.values))
                out.append(dict(theta=theta,expected=count,ell=e,injected=ratio,n=nrep,selection=mode,
                                kept=np.count_nonzero(ww),center=label,beam=ps,alpha=alpha,mc_se=se,raw=raw,
                                denominator=den.sum()/ww.sum(),den_snr=den.sum()/(den.std()*np.sqrt(len(den))),
                                rms_offset=np.sqrt(np.average(data.offset.values**2,weights=ww))))
    return out


def main(reps,workers):
    grid=[(3.,70),(5.,70),(5.,150),(8.,150),(5.,500)]
    shapes=[(.1,1.),(.2,1.),(.2,.55),(.3,1.)]
    settings=[(s,n,e,r) for s,n in grid for e,r in shapes]
    tasks=[(i,*args,reps) for i,args in enumerate(settings)]
    results=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for j,rows in enumerate(pool.map(run,tasks)):
            results.extend(rows)
            print(j+1,'/',len(tasks),settings[j],flush=True)
    out=pd.DataFrame(results)
    out.to_csv(ROOT/'results/centering_mock.csv',index=False,float_format='%.9g')
    t=out[(out.beam=='emp')&(out.selection=='all')&(out.ell==.2)&(out.injected==1.)]
    print(t[['theta','expected','center','alpha','mc_se','raw','rms_offset']].round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reps',type=int,default=20000)
    p.add_argument('--workers',type=int,default=5)
    a=p.parse_args()
    main(a.reps,a.workers)
