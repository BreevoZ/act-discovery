import numpy as np
from astropy.wcs import WCS
from actx import microwave_finite as f


def projection(mask):
    w=WCS(naxis=2)
    w.wcs.crpix=[21601.,7561. if mask else 7560.5]
    w.wcs.crval=[0.,0.]
    w.wcs.cdelt=[-1/120.,1/120.]
    w.wcs.ctype=['RA---CAR','DEC--CAR']
    return w


def test_full_method_on_seams_and_extreme_latitudes():
    x=np.array([0,21600,43199,732,41891])
    y=np.array([14,7560,10305,315,5466])
    u,v,idx,pt=f.fields(x,y,projection(False),projection(True))
    z=np.random.default_rng(1277).normal(size=len(idx[0]))
    other=f.a.box(x,y)
    # Match exact pixels in the independent direction calculation.
    assert (idx[0]<10320).all()
    data=np.sin(idx[0]*.4+idx[1]*.7)
    val=np.sin(other['v']*.4+other['u']*.7)
    dx=f.a.offsets(x)
    dy=f.a.offsets(y)
    reference=f.a.measure(other,dx,dy,[val],np.array([2.]),f.TRIALS)
    for j,d in enumerate(f.TRIALS):
        a=f.evaluate(u-d*dx*f.ARCMIN/60.,v+d*dy*f.ARCMIN/60.,pt,[data,z*0.+4.])
        np.testing.assert_allclose(a[:,0],reference[:,0,j,0,1:],atol=1.e-7)
        np.testing.assert_allclose(a[:,1],0.,atol=1.e-10)
