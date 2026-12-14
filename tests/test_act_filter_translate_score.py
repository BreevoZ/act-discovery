import numpy as np
from actx import act_filter_translate_score as t


def test_power_phase_transform():
    x=np.r_[2.+.75*t.C-.25*t.S,6.]
    y=t.transform()@x
    np.testing.assert_allclose(y[t.M:],[6.,2.,.75/np.sqrt(2.),-.25/np.sqrt(2.),2.])


def test_sky_statistics():
    rng=np.random.default_rng(119771)
    n=220
    ok=np.ones((n,3),bool)
    ok[::3,1]=False
    v=t.f.Data(rng.uniform(0.,360.,n),ok,ok,rng.normal(size=(n,3,8)),
              rng.normal(size=(n,3,3)),np.ones(n,bool),np.ones(n,bool))
    raw=rng.normal(size=(ok.sum(),9,6,3))
    d=rng.normal(size=raw.shape[:2])
    for case in ['main','fixed','short']:
        sky,response=t.augmented(raw,d,case)
        tab=t.sufficient(v,sky,response)
        q=t.f.rowsum(tab,v.fold(),t.f.FOLDS)
        w,p,x=t.solve(q[None])
        ref,y,shift=t.direct(v,sky,response,w[0])
        np.testing.assert_allclose(p[0],ref,atol=1.e-11)
        np.testing.assert_allclose(x[0],y,atol=1.e-11)
        out=t.features(p,x,np.array([n]))[0]
        np.testing.assert_allclose(out[:,4],shift,atol=1.e-11)
