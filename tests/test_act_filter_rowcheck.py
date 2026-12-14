import numpy as np
import pytest
from scipy.interpolate import BarycentricInterpolator
from actx import act_filter_rowcheck as z


def test_missing_values():
    rng=np.random.default_rng(12472)
    a=rng.normal(size=(6,z.HEIGHT,2))
    result=z.native(a)
    for j,d in enumerate(z.GAPS.values()):
        for r in (0,3,9,14):
            k=z.WIDTH+z.CENTER[r]
            x=BarycentricInterpolator(d,a[:,d+k,:],axis=1,rng=124)(0.)
            np.testing.assert_allclose(x,result[:,r,:,j+1],atol=3.e-11)
            b=a.copy()
            b[:,k,:]+=80.
            np.testing.assert_array_equal(z.native(b)[:,r,:,j+1],result[:,r,:,j+1])
        assert z.bounds(list(z.GAPS)[j])[0]>0.
    with pytest.raises(ValueError):
        z.hold_weights(np.array([-1,0,1]))


def test_global_parity():
    rng=np.random.default_rng(12473)
    centers=np.array([300,303,90,85,1234])
    pos=centers[:,None]+np.arange(-z.WIDTH,z.WIDTH+1)
    shift=np.array([-.865,.624,0.,.99,-.111])
    a=rng.normal(size=(len(centers),z.HEIGHT,2))
    p=z.interlace(a,centers,shift)
    for k in (0,1):
        b=a.copy()
        b[pos%2==1-k]=1.e6
        np.testing.assert_array_equal(z.interlace(b,centers,shift)[:,:,:,2+k],p[:,:,:,2+k])
    for j in (0,1,2,3):
        for i in range(len(centers)):
            for q in (0,7,14):
                point=centers[i]+z.CENTER[q]+shift[i]
                ok=np.arange(z.HEIGHT)
                if j>1:
                    ok=ok[pos[i]%2==j-2]
                near=ok[np.argsort(abs(pos[i,ok]-point))[:[16,24,12,12][j]]]
                ref=BarycentricInterpolator(pos[i,near],a[i,near],rng=125)(point)
                np.testing.assert_allclose(ref,p[i,q,:,j],rtol=1.e-9,atol=1.e-10)
