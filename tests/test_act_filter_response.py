import numpy as np
from actx import act_filter_response as r


def test_restricted_white_bound_and_offset_series():
    a=r.a
    ra=np.array([0.,178.4,180.003,245.,1.])
    dec=np.array([-54.6,-35.,-42.,-50.,-27.])
    tags,z,d,noise,h,floor=r.batch(ra,dec)
    _,_,rad,area=a.layout(ra,dec)
    w=a.kernels(rad,area)[0]
    x=a.basis(rad)[:,:,[0,1,-1]]
    xt=x.swapaxes(1,2)*(area*(rad<=a.CAP))[:,None]
    exact=np.linalg.solve(xt@x,xt)
    np.testing.assert_allclose(exact[:,0]+d[:,1:2]*exact[:,1],
            np.einsum('ni,nip->np',h,w[:,:a.K]),atol=1.e-11)
    lam=.05**2/(4.*a.SIGMA**2)
    shift=z[:,:,tags.index(('circle',.05))]
    deriv=z[:,:,tags.index(('derivative',1.))]
    center=z[:,:,tags.index(('width',1.))]
    assert np.max(abs(shift-center-lam*deriv))<3.e-5
    offset=np.mean([z[:,:,tags.index((f'pa{ang:03}',.25))] for ang in range(0,360,45)],axis=0)
    np.testing.assert_allclose(offset,z[:,:,tags.index(('circle',.25))],atol=3.e-7)
