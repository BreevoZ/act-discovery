import numpy as np
import pandas as pd
from scipy.special import eval_jacobi
from actx import racs_axis_window as w


def test_wigner_recurrence():
    theta=np.deg2rad(np.array([0.,.02,.3,.5,1.,3.,6.,8.,24.,75.,120.,180.]))
    count=0
    for ell,x in w.basis(theta):
        count+=1
        if ell in [2,3,4,5,9,12,65,230,431,739,1000]:
            ref=np.cos(theta*.5)**4*eval_jacobi(ell-2,0.,4.,np.cos(theta))
            np.testing.assert_allclose(x,ref,rtol=1.e-8,atol=1.e-9)
    assert count==999


def test_probe_matrices_and_radial_response():
    rng=np.random.default_rng(9520)
    n=63
    z=pd.DataFrame(dict(id=np.arange(n),ra=rng.uniform(-1.,1.,n)%360.,
                          dec=rng.uniform(-40.,-38.,n),pa=rng.uniform(0.,180.,n)))
    m=w.setup(z)
    ops=list(w.projectors(m))
    y=rng.normal(size=n)+1.j*rng.normal(size=n)
    _,ref=w.a.fit(m.w,m.geom,m.h,y,m.code)
    _,_,_,(ok,count,score)=w.a.fit(m.w,m.geom,m.h,y,m.code,record=True)
    for k,key in enumerate(w.KINDS):
        h=w.quadratic(m,key,ops)
        mat=h.toarray()
        np.testing.assert_allclose(mat,mat.conj().T,atol=1.e-14)
        np.testing.assert_allclose(np.vdot(y,h@y),ref[k],atol=1.e-12)
        trace=mat.diagonal().real.sum()
        if k<=1:
            assert np.all(mat.diagonal()==0.)
        else:
            assert trace>0.
        b,far=w.radial(m.w,h)
        i,j=np.triu_indices(n,1)
        xyz=w.a.d.r.o.rb.xyz(z.ra.values,z.dec.values)
        theta=2.*np.arcsin(np.linalg.norm(xyz[i]-xyz[j],axis=1)/2.)
        phase=w.a.d.a.transport(z.ra.values[i],z.dec.values[i],z.ra.values[j],z.dec.values[j])
        ell=129
        cov=np.cos(theta*.5)**4*eval_jacobi(ell-2,0.,4.,np.cos(theta))
        target=trace+2.*np.sum((mat[i,j]*phase.conj()).real*cov)
        use=b!=0.
        vec=list(w.basis(np.deg2rad(np.flatnonzero(use)*w.STEP),ell))[-1][1]
        bound=(ell*np.deg2rad(w.STEP))**2*abs(mat).sum()/8.
        np.testing.assert_allclose(b[use]@vec,target,atol=bound,rtol=0.)
