import numpy as np
from actx import act_filter_translate as t


def test_polynomial_and_native_samples():
    x=np.arange(-t.FULL,t.FULL+1,dtype=float)/10.
    shift=np.array([-.73,0.,.5,.98])
    p=1.+x+2.*x**5
    field=np.broadcast_to(p[None,:,None],(4,len(p),3))
    for k in [12,16]:
        output=t.translate(field,shift,k)
        y=(np.arange(-7,8)+shift[:,None])/10.
        np.testing.assert_allclose(output[:,:,2],1.+y+2.*y**5,atol=1.e-12)
        np.testing.assert_allclose(output[1],field[1,8:-8],atol=1.e-14)


def test_frequency_response_and_central_phase():
    modes=t.modes()
    assert modes[3]['max']<1.e-8 and modes[-1]['max']>.01
    for v in [-.49,0.,.49]:
        z=np.array([v])
        y=z+2000.
        col=np.arange(19000-13,19000+14)[None]
        rr,w=t.geometry(np.array([19000.]),y,col,y[:,None]+np.arange(-7,8))
        assert rr[0,7,13]==0. and np.all(w>0.)
