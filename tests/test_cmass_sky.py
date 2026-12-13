from actx import cmass_sky as a
import numpy as np


def test_explicit_linear_combinations():
    rng=np.random.default_rng(71)
    for foot,code in [('act','pol_low'),('external','mv_low')]:
        k=a.z.cg.fields(foot)
        x=rng.normal(size=(301,len(k)+1))
        t={'scatter':(x.T@x)[None]}
        for p in a.VIEWS:
            for q in a.VIEWS:
                h=a.project(t,foot,'main',code,p,q)
                def feature(name,view):
                    v=x[:,k.index(name)]
                    c=x[:,k.index(name+'_ctrl')]
                    return {'center':c+v,'control':c,'paired':v}[view]
                u=np.column_stack([feature('x'+str(i),p) for i in range(4)]+[x[:,-1],feature(code,q)])
                np.testing.assert_allclose(h[0],u.T@u,atol=1.e-12)
