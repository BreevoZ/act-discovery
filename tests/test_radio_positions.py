import numpy as np
import pandas as pd
from actx import radio_positions as a


def test_aligned_migration():
    x,y=np.indices((3,3)).reshape(2,-1)
    ra=np.repeat([50.,240.,70.,315.],9)
    dec=np.repeat([-17.,-10.,10.,8.],9)
    t=pd.DataFrame(dict(ra=ra,dec=dec,x=np.tile(x,4),y=np.tile(y,4)))
    sx,sy=a.lm.mix.lc.orient(ra,dec)
    u,v=a.lm.mix.labels(t)
    residual=np.column_stack([np.ones(len(t)),sx*(u==0)*7.,sy*(v==0)*3.])
    w=a.sums(t,residual)
    out=a.migration(w.sum(axis=0))
    np.testing.assert_allclose(out,[7.,0.,0.,3.,0.,0.,7.,3.,5.,0.,0.,0.],atol=1.e-10)


def test_convention_seam():
    t=pd.DataFrame(dict(ra=[0.],dec=[-55.]))
    z=dict(center=np.zeros(2,int),slot=np.zeros(2,int),source=np.arange(2),
           ra=np.array([360.-18/3600.,360.-21/3600.]),dec=np.array([-55.+20/3600.,-55.+15/3600.]))
    p=a.s.project(t,z)
    np.testing.assert_allclose(a.differences(t,p),[[2.,9.,5.]],atol=1.e-8)
