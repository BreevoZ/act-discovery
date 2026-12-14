"""Direct refits including dropped rare strata."""
import numpy as np
import pytest
from actx import scatter_regression as r


def direct(x,y,w,strata):
    _,idx=np.unique(strata,return_inverse=True)
    z=np.column_stack([x,np.eye(idx.max()+1)[idx]])
    a=np.sqrt(w)[:,None]
    return np.linalg.lstsq(z*a,y*a,rcond=None)[0]


@pytest.mark.parametrize('rare',[True,False])
def test_unequal_exposure_group_deletion(rare):
    gen=np.random.default_rng(3617)
    x=gen.normal(size=420)+17.
    w=gen.uniform(.1,2.,len(x))
    st=gen.integers(0,6,len(x))
    parent=gen.integers(300,320,len(x))
    if rare:
        st[parent==303]=8
        st[0]=9
    y=gen.normal(size=(len(x),4))+gen.normal(size=4)*x[:,None]+gen.normal(size=(10,4))[st]
    fit=r.ols(x,y,w,st,parent)
    point=direct(x,y,w,st)
    np.testing.assert_allclose(fit.value,point[0],atol=1.e-11)
    np.testing.assert_allclose(fit.intercepts,point[1:],atol=1.e-11)
    for j,k in enumerate(fit.keys):
        use=parent!=k
        val=direct(x[use],y[use],w[use],st[use])
        np.testing.assert_allclose(fit.loo[j],val[0],atol=1.e-11)
    np.testing.assert_allclose(fit.leverage.sum(),1.)
    alt=r.ols(x,y[:,0],w*27,st,parent)
    np.testing.assert_allclose(alt.loo[:,0],fit.loo[:,0])
    np.testing.assert_allclose(alt.leverage,fit.leverage)


def test_degenerate_strata():
    j=np.arange(35)
    with pytest.raises(ValueError,match='variation'):
        r.ols(j,j,np.ones(len(j)),j,j)
    with pytest.raises(ValueError):
        r.ols(j,j,-np.ones(len(j)),j,j)
