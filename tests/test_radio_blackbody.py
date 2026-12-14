import numpy as np
import pytest
from actx import radio_blackbody_data as d


def test_center_restricted_belt_and_gram_accounting():
    rng=np.random.default_rng(978)
    n=165
    z=dict(ra=rng.uniform(0.,360.,n),dec=rng.uniform(-25.,25.,n),
           neighbor=rng.uniform(0.,10.,n),cluster=rng.uniform(0.,50.,n),
           flux=rng.choice([3.,8.,15.,40.,50.,90.,200.,520.],n),
           channel=rng.choice([255,255,255,127,39,3],(n,5)))
    z['dec'][:2]=[-19.5,19.5]
    z['channel'][:2]=255
    i,mask=d.selection(z)
    assert np.all(abs(z['dec'][i])<19.5)
    field=rng.normal(size=(len(i),5,3,d.NR))
    field[~mask]=1.e8
    y=d.summarize(z,i,mask,field)
    d.check(dict(**y,slots=mask.sum()),len(i))
    raw=field[:,1:][mask[:,1:]]
    x=d.contrasts(raw).reshape(len(raw),-1)
    np.testing.assert_allclose(y['ref'].sum(axis=0)[1:,1:],x.T@x,atol=1.e-11)
    v=d.average(field,mask)
    np.testing.assert_allclose(y['values'][:,0].sum(axis=0),v.sum(axis=0))
    q=d.b.clear(z['channel'][i],2)
    use=q[:,0]&(q[:,1:].sum(axis=1)>=2)
    target=np.stack([row[1:][k[1:]].mean(axis=0) for row,k in zip(field[use],q[use])])
    np.testing.assert_allclose(y['values'][:,2,1].sum(axis=0),target.sum(axis=0))
    with pytest.raises(ValueError):
        d.average(field,mask&False)


def test_contrast_matrix_uses_each_native_interval():
    w=d.contrasts(np.eye(d.NR)).T
    assert w.shape==(6,18)
    np.testing.assert_equal(w.sum(axis=1),0.)
    np.testing.assert_equal(w@np.arange(d.NR),[-1.,-1.,-1.,3.,1.,-2.])
    assert np.linalg.matrix_rank(w)==6
    np.testing.assert_equal(d.s.LIMITS[d.LO],np.r_[np.array(d.s.RANGES)[:,0],3.])
    np.testing.assert_equal(d.s.LIMITS[d.HI],np.r_[np.array(d.s.RANGES)[:,1],4.])
