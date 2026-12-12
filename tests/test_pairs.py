import numpy as np
import pandas as pd
from actx.geometry import destination,vector,modes
from actx.pair_sky import reflected,statistic,RADII
from actx.measure import R,annulus


def test_companion_cancels_on_sphere():
    a,d=.05,-55.
    b,e=destination(a,d,26.,.7)
    ra,dec,angle=reflected(a,d,b,e)
    np.testing.assert_allclose(abs(vector(b,e,ra,dec)),26.,atol=1e-10)
    def draw(x,y):
        u,v=destination(x,y,8*R[:,None],np.arange(128)*2*np.pi/128)
        c=modes(np.exp(-abs(vector(u,v,b,e))**2/200.))[None]
        return np.stack([annulus(c,l,h) for l,h in RADII],axis=1)
    host,mirror=draw(a,d),draw(ra,dec)
    p=pd.DataFrame(dict(host=[0],phi=[.7],angle=[angle]))
    for m in range(1,5):
        np.testing.assert_allclose(statistic(p,host,mirror,m),0,atol=1e-11)


def test_smooth_foreground_cancellation():
    p=pd.DataFrame(dict(host=[0],phi=[.7],angle=[-.7]))
    for m in range(1,5):
        c=np.zeros((1,len(R),5),complex)
        c[0,:,m]=R**m*(2+1j)
        v=np.stack([annulus(c,l,h) for l,h in RADII],axis=1)
        np.testing.assert_allclose(statistic(p,v,0*v,m),0,atol=1e-13)
