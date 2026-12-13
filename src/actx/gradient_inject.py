"""Z3b. Analytic and real-pixel response to deflection-like Gaussian dipoles."""
import numpy as np
import pandas as pd
from scipy import fft
from .gradients import wave,samples,LABELS,GRID,band,ARCMIN,DELTA,OUT


def theoretical(sigma):
    k=np.linspace(.1,3.,20001)            # radians of phase / arcmin
    l=k/ARCMIN
    transfer=band(l,2200.,2900.,4500.,5500.)*(3500./l)**2
    return .5*sigma**4*np.trapezoid(k**3*transfer*np.exp(-.5*(sigma*k)**2),k)


def experiment(n,dec,sigma,offset,angle):
    n=int(n)
    x,y=n*.5+np.asarray(offset)
    yy,xx=np.indices((n,n),float)
    dx=(xx-x)*.5*np.cos(np.deg2rad(dec))
    dy=(yy-y)*.5
    scale=np.exp(-.5*(dx*dx+dy*dy)/sigma**2)
    g=np.exp(1j*angle)
    v=-(g.real*dx+g.imag*dy)*scale
    # Exact target, blackbody spectra differing from tSZ and dust.
    p,q=-3.,-.28
    f={k:np.full_like(GRID,t) for k,t in dict(p=p,q=q,gamma=1.-p*q,q_C=-.19).items()}
    sky=np.stack([v+2.*p*scale,q*v+2.*scale,v,-.19*v+2.*scale])
    z=samples(sky,np.array([x]),np.array([y]),dec,f)[0]
    h=dict(zip(LABELS,-np.conj(g)*z))
    return dict(n=n,dec=dec,sigma=sigma,x=offset[0],y=offset[1],angle=angle,analytic=theoretical(sigma),
                regular=h['B'].real,thermal_free=h['T'].real,cross=h['T'].imag,
                Y=h['Y'].real,closure=abs(h['closure']),q_error=abs(h['qT']-q*h['T']))


def main():
    rng=np.random.default_rng(258466)
    out=[]
    for sigma in [1.,1.6,2.5]:
        for dec in [0.,13.,19.]:
            for j in range(12):
                offset=[0.,0.] if j==0 else rng.uniform(-.5,.5,size=2)
                out.append(experiment(288,dec,sigma,offset,rng.uniform(-np.pi,np.pi)))
    a=pd.DataFrame(out)
    a['gain']=a.thermal_free/a.analytic
    a['cross_fraction']=a.cross/a.analytic
    a['monopole_error']=(a.regular-a.thermal_free)/a.analytic
    print(a.groupby('sigma')[['gain','monopole_error','cross_fraction']].agg(['min','mean','max']).round(6))
    a.to_csv(OUT/'gradient_inject.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()

