import numpy as np
import pytest
from actx.angular_pair_density import parts,split


def test_median_uses_weights_and_contrasts():
    n=[10]*5+[100]*3
    pairs=[4,7,16,10,6,210,210,210]
    high,cut=parts(n,pairs)
    assert cut==4.2
    assert high.sum()==3
    with pytest.raises(ValueError):
        parts(n,n)
    x=np.array(n)
    y=x[:,None]*np.arange(8.)[:,None]
    (a,v,m),(b,w,k),(d,u,f)=split(x,y,high)
    assert np.allclose([a[0],b[0],d[0],v[0],w[0],u[0]],[2.,6.,4.,.5,1./3.,5./6.])
    assert np.allclose(f,(5./6.)**2/(.25/4.+1./18.))
