import numpy as np
from actx import racs_affine_sample as a


def test_initial_selection_has_no_low1_input():
    z={k:np.full(7,v) for k,v in dict(near=100.,back=True,sep=6.,p_near=100.,
                                       p_single=True,p_flag=0).items()}
    for i,(k,v) in enumerate(dict(near=90.,back=False,sep=6.01,p_near=90.,
                                 p_single=False,p_flag=1).items()):
        z[k][i]=v
    use=np.all(list(a.stages(z).values()),axis=0)
    np.testing.assert_array_equal(np.flatnonzero(use),[6])
