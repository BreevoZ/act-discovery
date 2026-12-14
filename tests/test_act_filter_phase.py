import numpy as np
from actx import act_filter_phase as p


def test_factors():
    d,y,x=np.mgrid[-2:3,-3:4,-4:5]
    parts=p.factors(d+2.*x+3.*y+d*y+2.*d*y*x)
    for k,v in [('v_d',d),('v_y',3.*y),('v_x',2.*x),('v_dy',d*y),
                ('v_dyx',2.*d*y*x),('v_dx',0.),('v_yx',0.)]:
        np.testing.assert_allclose(parts[k],np.var(v),atol=1.e-15)


def test_tapered_native_dual():
    ra,dec,phase=p.positions('south',4)
    c,r,d,a=p.a.layout(ra[:20],dec[:20])
    h=np.eye(5)
    for edge in p.TAPER:
        k,e,m=p.check_filters(p.a.basis(d),d,a,edge,h)
        assert e<1.e-11 and m<1.e5
        if edge==0.:
            np.testing.assert_allclose(k,p.a.kernels(d,a)[0][:,:5],atol=1.e-11)
