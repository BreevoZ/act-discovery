import numpy as np
from actx import microwave_selection as q


def test_incidence_and_support():
    # Each region except the last has cells of sizes 1,3,3,1.
    label=np.tile([0,0,0,0,1,1,1,1],8)
    hit=np.tile([0,1,1,1,0,0,0,1],8).astype(bool)
    sky=np.repeat(np.arange(8),8)
    hit[sky==7]=False
    z=np.column_stack([9.*hit,9.*hit-label,sky])
    base,stats=q.stratified(sky,[(label,z)],hit)
    assert base['shared']==7 and base['support1']==56
    assert base['q1']==.75 and base['q2']==.25
    np.testing.assert_allclose([stats[0]['incidence'],stats[1]['within'],stats[2]['total']],
                               [4.5,1.,0.])
    assert stats[1]['total']==5.5
    # A different directional contrast can use a partially disjoint set of regions.
    axis=1-label
    axis[sky==0]=-1
    meta,s=q.stratified(sky,[(label,z),(axis,z)],hit)
    assert meta['shared']==7 and meta['support2']==48
    np.testing.assert_allclose([p['total'] for p in s],0.,atol=1.e-12)


def test_empty_support():
    sky=np.arange(30)
    label=sky%2
    z=sky[:,None].astype(float)
    meta,table=q.stratified(sky,[(label,z)],label==1)
    assert meta['valid']==0 and not table
