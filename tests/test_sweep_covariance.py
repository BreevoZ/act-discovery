import numpy as np
from actx import sweep_covariance as c


def test_wishart_projection():
    rng=np.random.default_rng(27188)
    n,g,p=16000,13,4
    k=np.eye(p)*(1.-c.COMMON)+np.full((p,p),c.COMMON)
    kernel=np.broadcast_to(k[:,0],(n,p))
    for coef,sd in [(0.,1.),(.65,1.),(.5,np.sqrt(.7))]:
        x=rng.normal(size=(n,g,p))@np.linalg.cholesky(k).T
        r=coef*sd
        y=(r*x[:,:,0]+np.sqrt(1.-r*r)*rng.normal(size=(n,g)))*sd
        y-=y.mean(axis=1,keepdims=True)
        norm=np.linalg.norm(y,axis=1)
        direct=(x*y[:,:,None]).sum(axis=1)/(norm**2)[:,None]
        a=(direct-coef*kernel)*norm[:,None]
        b=c.noise(rng,kernel,sd,coef,np.zeros(n,int))
        target=k-(coef*sd)**2*np.outer(kernel[0],kernel[0])
        for uses in [a,b]:
            np.testing.assert_allclose(np.cov(uses.T),target,atol=.051)
            np.testing.assert_allclose(uses.mean(axis=0),0.,atol=.025)
        approx=coef*kernel+b/(sd*np.sqrt(rng.chisquare(g-1,n)))[:,None]
        np.testing.assert_allclose(np.cov(direct.T),np.cov(approx.T),atol=.011)
