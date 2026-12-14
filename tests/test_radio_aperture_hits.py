import numpy as np
import pandas as pd
from actx import radio_aperture_hits as h


def test_bands_count_all_components_and_assign_inclusive_edges():
    r=np.r_[h.d.EDGE,h.d.EDGE[2],h.d.EDGE[2]+.001]
    i=np.r_[np.arange(6),2,2]
    mask,n,peak=h.code(7,i,r,np.arange(1.,9.))
    np.testing.assert_equal(n.sum(axis=1),[1,1,3,1,1,1,0])
    assert peak[2,2]==7 and peak[2,3]==8
    assert mask[2]==12
    for j,limit in enumerate(h.d.RADII):
        disk,ann=h.flags(dict(mask=mask[:,None]),j)
        for k in range(7):
            u=r[i==k]
            assert disk[k]==np.any(u<=limit)
            assert ann[k]==np.any((u>limit)&(u<=np.sqrt(2.)*limit))


def test_all_offsets_and_wrap_and_empty_reference():
    q=pd.DataFrame(dict(ra=[.0002,45.,222.],dec=[-30.,5.,0.]))
    x,d=h.u.positions(q,6)
    ra,dec=h.o.geo.destination(np.r_[q.ra.values[:1],q.ra.values[:1],x[1:2]],
         np.r_[q.dec.values[:1],q.dec.values[:1],d[1:2]],np.array([.8,2.9,1.4]),0.)
    cat=dict(ra=ra,dec=dec,flux=np.array([2.,8.,3.]))
    g=h.u.identify(q,'nvss',(ra,dec,np.arange(3),None),False)
    y=h.build(q,g,cat,False)
    a,b=h.flags(y)
    np.testing.assert_equal(a,[True,False,False])
    np.testing.assert_equal(a,b)
    np.testing.assert_equal(h.flags(y,slot=6)[0],[False,True,False])
    np.testing.assert_equal(y['number'].sum(axis=1),[2,0,0])
