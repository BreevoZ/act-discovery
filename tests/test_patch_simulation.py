import numpy as np
from actx import patch_simulation as s


def test_continuous_wave():
    rng=np.random.default_rng(205)
    q=rng.normal(size=(18,2,6,len(s.px.WAVE),s.px.DIRECTIONS,2))
    exp=np.ones((18,2,6))
    draws=11
    z=s.injected('wave15',exp,None,q,np.random.default_rng(145),draws)
    rng=np.random.default_rng(145)
    k=rng.integers(0,s.px.DIRECTIONS,draws)
    phase=rng.uniform(0.,2.*np.pi,draws)
    for i in range(draws):
        v=q[:,:,:,1,k[i]]
        direct=5.*np.sqrt(2.)*(v[...,0]*np.cos(phase[i])-v[...,1]*np.sin(phase[i]))
        np.testing.assert_allclose(z[i],direct,atol=1.e-12)


def test_block_sums():
    rng=np.random.default_rng(108)
    exp=rng.uniform(0.,20.,(29,2,6))
    exp[:,1]*=exp[:,0]/20.  # A projection cannot retain more power than it starts with.
    y=rng.normal(size=(57,29,2,6))
    tests,mean,se=s.summarize(y,exp)
    for i in [0,25,42]:
        for j in [0,3,5]:
            a,b=exp[:,:,j].T
            x,z=y[i,:,:,j].T
            data=s.ps.linearize(a,b,x[:,None,None],z[:,None,None])
            ix=[0,1,4,3]
            np.testing.assert_allclose(mean[i,:,j],data[0][ix,0,0])
            np.testing.assert_allclose(se[i,:,j],np.linalg.norm(data[1][:,ix,0,0],axis=0)*np.sqrt(29/28))
