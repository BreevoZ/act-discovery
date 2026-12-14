from itertools import permutations,product
import numpy as np
from actx import translation_moments as m


def test_small_exact_covariance():
    # Enumerate every joint label permutation. Integrate over a general
    # field with a common random offset and independent system errors.
    n,k,r,q=4,2,2,3
    mu,a,b=1.5,.75,.8
    for h in [0,1,2]:
        p=sorted(set(permutations(m.patterns(n,k,r,h))))
        z=np.array(list(product(p,repeat=q)))
        x=(z<2)/r-1./n
        y=(z%2==0)-float(k)/n
        v=np.sum(x*(y-y.mean(axis=1,keepdims=True)),axis=1)/(q-1)
        w=v.sum(axis=1)
        for rho in [0.,.35,1.]:
            first=(1.-rho)*mu*w.mean()
            second=(1.-rho)*((mu**2+a**2)*(w*w).mean()+b**2*(v*v).sum(axis=1).mean())
            np.testing.assert_allclose(m.moments(n,k,r,h,q,mu,rho,a,b),
                              (first,second-first**2),atol=2.e-14)
