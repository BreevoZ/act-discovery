"""U. Same nominal angular passbands as P3 at the new locations."""
from time import monotonic
import numpy as np
import pandas as pd
from .external_maps import inputs
from .angular_fields import PRESSURE,VARIANTS,BANDS,loc,coefficients,apply,MAXIMUM
from .bridge_measure import atomic
from .fetch import DERIVED

FOLDER=DERIVED/'external_bands'


def run():
    a,_=inputs()
    where=loc(a.ra.values,a.dec.values)
    FOLDER.mkdir(exist_ok=True)
    start=monotonic()
    for name in PRESSURE+VARIANTS:
        ell,b=coefficients(name,MAXIMUM,resume=True)
        out={key:apply(ell,b,key,where) for key in BANDS}
        assert all(np.isfinite(v).all() for v in out.values())
        atomic(FOLDER/(name+'.npz'),ids=a.id.values,**out)
        print(name,len(a),round(monotonic()-start,1),flush=True)


def read(a):
    result={}
    for name in PRESSURE+VARIANTS:
        with np.load(FOLDER/(name+'.npz')) as z:
            np.testing.assert_equal(z['ids'],a.id.values)
            for key in BANDS:
                result[name+'_'+key]=z[key]
    return pd.DataFrame(result)


if __name__=='__main__':
    run()

