"""M. Geometrical tests of imperfect companion subtraction in a flat tangent plane."""
import numpy as np
import pandas as pd
from .neighbor_measure import contrast,ANGLES,SIGMA
from .sky_basis import BEAM
from .fetch import ROOT


def mock():
    # Unit central height after beam and aperture convolution. Average and
    # extreme leakage over a uniform relative orientation.
    phi=np.linspace(0,2*np.pi,256,endpoint=False)[:,None]
    rows=[]
    for d in [3.,5.,8.,12.,20.]:
        v=d*np.exp(1j*ANGLES)
        for scale in [1.,2.,4.]:
            for delta,e in [(0,0),(.25,0),(.5,0),(0,.2),(.5,.2)]:
                width2=SIGMA**2+BEAM**2
                s1=width2+(scale*(1+e))**2
                s2=width2+(scale*(1-e))**2
                radius=v*np.exp(-1j*phi)-delta
                comp=np.exp(-.5*(radius.real**2/s1+radius.imag**2/s2))
                target=np.exp(-.5*abs(v-d)**2/(scale**2+width2))
                for order in [1,3]:
                    w=contrast(order)
                    signal=comp@w
                    rows.append(dict(sep=d,sigma=scale,shift=delta,ellipticity=e,order=order,
                                     target=target@w,mean=signal.mean(),rms=np.sqrt(np.mean(signal**2)),
                                     extreme=abs(signal).max(),aligned=signal[0],noise=np.linalg.norm(w)))
    return pd.DataFrame(rows)


if __name__=='__main__':
    t=mock()
    assert t[t['shift'].eq(0)&t.ellipticity.eq(0)].extreme.max()<1.e-14
    t.to_csv(ROOT/'results/neighbor_mock.csv',index=False,float_format='%.10g')
    print(t[t.sep.isin([3.,5.])&(t.sigma==2)].round(6).to_string(index=False))
