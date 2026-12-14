import numpy as np
from actx import racs_mode_transfer as s


def test_pixel_profiles_and_continuum():
    rng=np.random.default_rng(977)
    ra=rng.uniform(0.,360.,130)
    dec=rng.uniform(-40.,-25.,len(ra))
    mode=s.k.design()['mid']
    ap,mid=s.profiles(ra,dec,mode,s.TRIALS)
    np.testing.assert_allclose(mid[:,0],1.,atol=1.e-10)
    for h,width in enumerate(s.W):
        ideal=s.integrals(s.RADII,width)
        np.testing.assert_allclose(ap[:,h].mean(axis=0),ideal,atol=.012)
        np.testing.assert_allclose(mid[:,h].mean(),mode.response(width=width),atol=2.e-4)
    for h,(_,delta,angle) in enumerate(s.TRIALS):
        if delta:
            np.testing.assert_allclose(mid[:,h].mean(),mode.response(offset=delta),atol=2.e-4)


def test_injected_templates_cancel_for_any_amplitude():
    rng=np.random.default_rng(979)
    n=24
    r=rng.uniform(.1,.6,(n,5,3))
    mid=rng.normal(size=(n,5,3))
    field=mid[:,:,:,None]*r[:,:,None,:]
    use=rng.uniform(size=(n,4))>.3
    use[:,:2]=True
    v=s.observations(field,mid,r,use)
    np.testing.assert_allclose(v[...,2],0.,atol=1.e-10)
    field[:,0,1,1]+=4.
    y=s.observations(field,mid,r,use)
    blocks=np.arange(n)%4
    means=s.means(y,blocks)
    np.testing.assert_allclose(means[:,2,1,1,2],4.,atol=1.e-10)
    for j in range(4):
        np.testing.assert_allclose(y[blocks!=j].mean(axis=0),means[j+1],atol=1.e-10)


def test_samples_and_references_keep_separate_axes():
    field=np.arange(8*9*4*3).reshape(8,9,4,3)
    ids=np.array([5,6,0])
    for cols in [np.arange(5),np.r_[0,5:9]]:
        mid=s.middle(field,ids,cols)
        assert mid.shape==(3,5,3)
        for i,j in np.ndindex(3,5):
            np.testing.assert_array_equal(mid[i,j],field[ids[i],cols[j],:3,1])
