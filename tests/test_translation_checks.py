import numpy as np
from actx import translation_checks as q


def test_shared_denominator_reduction():
    m=q.m
    rng=np.random.default_rng(863)
    shape=(17,7,3)
    z=rng.uniform(.1,1.,size=shape)
    z[:,:,2]=z[:,:,1]
    data=(z,rng.normal(size=shape+(2,3)),rng.normal(size=shape+(5,8,3)),
          rng.normal(size=shape+(2,5,8)),rng.normal(size=shape+(2,3)))
    names=q.selection('west')
    short=q.reduce(data)
    w=rng.uniform(0.,1.,(9,len(z)))
    full=m.fits(data,w)
    val=q.fits(w,short,names)
    np.testing.assert_allclose(q.summarize(full[:,:,5,2,:],names),val,atol=2.e-12)
    for j,(field,proj) in enumerate(names):
        x=m.projections(full,'local',field)
        np.testing.assert_allclose(x[proj],val[:,j],atol=2.e-12)
    np.testing.assert_allclose(q.effect(val)[:,:,2],val@m.EFFECT['extra'],atol=2.e-12)
