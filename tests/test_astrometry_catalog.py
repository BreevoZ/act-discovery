import io
import numpy as np
import pytest
from actx import astrometry_catalog as a


def test_compare_catalog_lines():
    fields=list(a.COLUMNS)+[f'other{i}' for i in range(250-len(a.COLUMNS))]
    header=''.join(f'field[{k}] test\n' for k in fields)+'<DATA>\n'
    buf=(header+'1|2|3|4|5|6|7|8\n<END>\n').encode()
    values=np.arange(1.,8.)[None]
    assert a.compare(values,io.BytesIO(buf))==1
    with pytest.raises(AssertionError):
        a.compare(values+1.,io.BytesIO(buf))
    with pytest.raises(ValueError):
        a.compare(np.vstack([values,values]),io.BytesIO(buf))
