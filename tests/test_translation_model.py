import numpy as np
import pytest
from actx import translation_model as m


def random_data():
    rng=np.random.default_rng(340)
    pre=(12,m.SHIFTS,3)
    f=len(m.t.FIELDS)
    return (rng.uniform(1.,3.,size=pre),rng.normal(size=pre+(2,3)),
        rng.normal(size=pre+(f,8,3)),rng.normal(size=pre+(2,f,8)),rng.normal(size=pre+(2,3)))


def test_diagonal_model():
    rng=np.random.default_rng(104)
    for k in [3,4,5,7,11]:
        row,col,d=rng.normal(size=(3,k))
        M=row[:,None]+col[None,:]+np.diag(d)
        w=m.aligned(k)
        np.testing.assert_allclose(w.sum(axis=1),0.,atol=1.e-14)
        np.testing.assert_allclose(w.sum(axis=2),0.,atol=1.e-14)
        np.testing.assert_allclose(np.einsum('aij,ij->a',w,M),d,atol=1.e-13)
        np.testing.assert_array_equal(np.diagonal(w,axis1=1,axis2=2),np.eye(k))
    with pytest.raises(ValueError):
        m.aligned(2)


def test_one_cell_derivatives():
    data=random_data()
    n=len(data[0])
    y,u=m.estimate(data)
    np.testing.assert_allclose(m.fits(data,np.ones((1,n)))[0],y,atol=2.e-13)
    eps=1.e-5
    approx=(m.fits(data,1.+eps*np.eye(n))-m.fits(data,1.-eps*np.eye(n)))/(2.*eps)
    np.testing.assert_allclose(approx,u,atol=2.e-10)
    np.testing.assert_allclose(m.primary(approx),m.primary(u),atol=2.e-10)
    np.testing.assert_allclose(y[:,4]+y[:,5],y[:,3],atol=1.e-14)
    np.testing.assert_allclose(y[:,:,2],y[:,:,0]-y[:,:,1],atol=1.e-14)
    assert m.primary(y).shape==(8,)


def test_known_alignment_and_total():
    y,_=m.estimate(random_data())
    y.fill(0.)
    rng=np.random.default_rng(869)
    y[:,5,2,0]=np.arange(m.SHIFTS)
    row,col=rng.normal(size=(2,m.SHIFTS))
    y[:,5,2,1:8]=row[:,None]+col[None,:]+np.diag([3.,-1.,-1.,-1.,-1.,-1.,-1.])
    x=m.projections(y,'local','matched')
    np.testing.assert_allclose(x['fixed'],y[:,5,2,1])
    np.testing.assert_allclose(x['tagged'],y[0,5,2,1:8])
    np.testing.assert_allclose(m.primary(y),[-1.,4.,0.,0.,-3.5,0.,0.,0.],atol=1.e-14)
