import numpy as np
import pandas as pd
from actx import pair_transfer as p


def test_groups_and_missing():
    rows=[]
    for reference in ['survey','unit']:
        for tag,place in p.ARMS:
            for band in ['near','far','near_minus_far']:
                for name in (p.SIGN if place=='north' else p.f.CORE):
                    rows.append(dict(reference=reference,tag=tag,place=place,partition='main',
                        band=band,kind='local',quantity=name,t=2.1,df=50,p=.04))
    v=p.decisions(pd.DataFrame(rows))
    assert len(v[v.family=='low'])==2
    np.testing.assert_allclose(v[v.family=='pressure'].adjusted,.08)
    h=v[v.family=='north']
    assert len(h)==1 and h.place.item()=='north'
    np.testing.assert_allclose(h.adjusted,h['tail'])
    w=p.decisions(pd.DataFrame(rows).query("tag=='high' or place=='act'"))
    np.testing.assert_allclose(w[w.family=='low'].adjusted,2*h.adjusted.item())


def test_mask():
    sky=p.f.Angular(np.arange(3),np.ones((3,5)),np.ones((3,5,5)),np.ones(3))
    z=p.subsample(sky,np.array([False,True,True]))
    assert z.angular.sum()==50 and z.pairs.sum()==10 and z.count.sum()==2
    np.testing.assert_array_equal(sky.block,z.block)
