import itertools
import numpy as np
import pandas as pd
from actx import racs_axis_split as a


def test_four_fold_pair_enumeration_and_exclusion():
    rng=np.random.default_rng(4376)
    n=56
    w=pd.DataFrame(dict(id=np.arange(n),ra=rng.uniform(0.,2.,n),dec=rng.uniform(-46.,-44.,n)))
    p=a.Geometry.from_pairs(a.d.pairs(w))
    h=a.kernel(w)
    y=np.exp(2.j*rng.uniform(0.,np.pi,n))
    code=a.folds(w)
    keep=np.arange(n)%8!=1
    center,valid,counts,(ok,num,scores)=a.fit(w,p,h,y,code,keep,record=True)
    assert np.any(num==2) and np.any(num==3)
    assert np.all(keep[p.i[ok]]&keep[p.j[ok]])
    for row,l in enumerate(np.flatnonzero(ok)):
        i,j=p.i[l],p.j[l]
        available=np.flatnonzero(valid[i]&valid[j])
        assert code[i] not in available and code[j] not in available
        cross=[]
        same=[]
        for m,k in itertools.product(available,repeat=2):
            u=y[i]-center[i,m]
            v=y[j]-center[j,k]
            (cross if m!=k else same).append((u.conjugate()*v*p.phase[l]).real)
        np.testing.assert_allclose(scores[row,[1,2]],[np.mean(cross),np.mean(same)],atol=1.e-12)
    altered=y.copy()
    altered[~keep]=1000.
    np.testing.assert_allclose(a.fit(w,p,h,altered,code,keep,record=True)[0],center)
    for k in range(4):
        members=np.flatnonzero((code==k)&keep)
        wt=h.norm.toarray()[:,members]
        z=h.numerator.toarray()[:,members]@y[members]
        np.testing.assert_array_equal((wt>0.).sum(axis=1),counts[:,k])
        np.testing.assert_allclose(z/wt.sum(axis=1),center[:,k],atol=1.e-12)


def test_assignments_follow_identifier_order():
    w=pd.DataFrame(dict(id=[66,32,84,75,42,102]))
    rev=w.iloc[::-1]
    np.testing.assert_array_equal(a.folds(w),a.folds(rev)[::-1])


def test_template_error_term_identity():
    p=a.Geometry(np.array([0]),np.array([1]),np.array([1.+0.j]),np.array([1.]))
    ref=np.array([[2.,-2.],[2.,-2.]])
    valid=np.ones_like(ref,dtype=bool)
    n,x=a.evaluate(p,np.ones(2,bool),np.zeros(2),ref,valid)
    np.testing.assert_allclose(x[:4],[0.,-4.,4.,0.])
    assert n==1
