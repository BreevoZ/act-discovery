import numpy as np
from scipy.special import expit
from actx import racs_noise_gpu as g


def test_host_solver_and_sizes():
    n=342
    rng=np.random.default_rng(122011)
    x=np.c_[np.ones(n),rng.normal(size=(n,8))]
    y=rng.integers(2,size=n).astype(float)
    ridge=np.diag(np.r_[0.,np.ones(8)])
    def cpu(beta,skip):
        eta=x@beta.T
        p=expit(eta)
        energy=np.logaddexp(0.,eta).sum(axis=0)-y@eta+.5*(beta[:,1:]**2).sum(axis=1)
        grad=(p-y[:,None]).T@x+beta@ridge
        h=np.stack([x.T@((pp*(1.-pp))[:,None]*x)+ridge for pp in p.T])
        return energy,grad,h
    solution,energy,steps=g.solve(cpu,rng.normal(size=(4,9)))
    expected=g.u.b.f.fit(x,y)
    np.testing.assert_allclose(solution,np.tile(expected,(4,1)),atol=1.e-7)
    assert steps<36 and sum(g.sizes(9549,289))<2**20
