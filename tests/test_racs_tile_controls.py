import numpy as np
from actx import racs_tile_controls as a


def test_stratified_permutation_holds_histograms():
    key=np.array([0,1,0,4,1,3,3,3,0,2,1])
    rng=np.random.default_rng(136)
    draw=a.scramble(rng,100,key)
    np.testing.assert_array_equal(key[draw],np.tile(key,(100,1)))
    np.testing.assert_array_equal(np.sort(draw,axis=1),np.tile(np.arange(len(key)),(100,1)))
    assert len(np.unique(draw[:,0]))==3
