import numpy as np
from actx import astrometry_clusters as c


def test_nearest_and_per_cluster_weight():
    ra=np.array([359.999,30.,122.,234.])
    dec=np.array([0.,-20.,-30.,10.])
    centers=(np.r_[ra,ra+.001],np.tile(dec,2))
    d=c.nearest(ra,dec,centers)
    np.testing.assert_equal(d[:,0],0.)
    q=c.summarize(d,np.arange(4),np.ones(4,bool),1.2)
    assert q['hits']==q['fields']==4 and q['rate']==1.
    assert q['expected']==q['se']==0.
