import numpy as np
import pandas as pd
from actx import alias_slice as s


def test_wavelength_margins_even_for_doublet_endpoints():
    table=s.bounds()
    assert len(table)==4 and table.gap.min()>5700.
    for fg in np.linspace(.43,.70,200):
        for w in [3727.092,3729.875]:
            r=(1.+fg)*table.vacuum.values/w
            assert np.all((r<2.35)|(r>2.47))
            for z in s.CLEAN:
                assert np.min(abs(s.C*np.log((1.+z)/r)))>5500.


def test_categories():
    t=pd.DataFrame(dict(z=[1.207,1.275,1.31,1.315,1.4,1.47,1.57]))
    flags=dict(s.selections(t))
    np.testing.assert_equal(np.flatnonzero(flags['gap']),[4])
    np.testing.assert_equal(np.flatnonzero(flags['match']),[0,1,6])
    np.testing.assert_equal(np.flatnonzero(flags['sky']),[3])
