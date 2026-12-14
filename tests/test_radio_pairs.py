import gzip
import numpy as np
import pandas as pd
import pytest
from actx import radio_pairs as a


def test_primary_geometry():
    t=pd.DataFrame(dict(dec=[-35.6,-35.5,-35.,-34.5,-33.,-30.,10.],
            lat=[22.,-50.,40.,-20.1,20.,19.,45.],mask=['S']*6+['I'],group=['single']*7))
    np.testing.assert_array_equal(a.select(t,'nvss').dec,[-34.5,10.])
    np.testing.assert_array_equal(a.select(t,'sumss').dec,[-35.6])


@pytest.mark.parametrize('tag',['nvss','sumss'])
def test_parser(tmp_path,tag):
    flux='flux_20_cm' if tag=='nvss' else 'int_flux_36_cm'
    axis='limit_major_axis' if tag=='nvss' else 'major_axis'
    keys=['name','ra','dec',flux,flux+'_error','ra_error','dec_error',axis]
    n={'nvss':26,'sumss':21}[tag]
    header=''.join('field['+k+'] = test\n' for k in keys+[str(i) for i in range(n-len(keys))])
    row='src|0.5|-39.0|31.2||.1|.3|'+('<' if tag=='nvss' else '')+'|'*(n-7)+'\n'
    path=tmp_path/'radio.gz'
    path.write_bytes(gzip.compress((header+'<DATA>\n'+row+'<END>\n').encode()))
    data=a.parse(tag,path)
    assert data['compact'][0]==1 and np.isnan(data['error'][0])
    assert data['dec'][0]==-39. and data['flux'][0]==31.2
    path.write_bytes(gzip.compress((header+'<DATA>\n'+row).encode()))
    with pytest.raises(ValueError):
        a.parse(tag,path)
