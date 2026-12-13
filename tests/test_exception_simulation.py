import numpy as np
from actx import exception_simulation as e


def test_two_symmetries():
    t=e.generate(draws=36000,batch=6000)
    assert np.isfinite(t.mcse).all()
    a=t[t.band=='all'].set_index(['model','quantity'])
    for n in ['normal','one_exception','one_cold']:
        for k in ['T','A','C']:
            r=a.loc[(n,k)]
            assert abs(r.value)<5.*r.mcse
    for n in ['two_pairs_shuffled','exchangeable_binary']:
        for k in ['A','C']:
            r=a.loc[(n,k)]
            assert abs(r.value)<5.*r.mcse
    assert a.loc[('two_pairs_50','T'),'value']>.8
    assert a.loc[('two_pairs_50','C'),'value']>.99
    assert a.loc[('paired_scatter','A'),'value']>.05
