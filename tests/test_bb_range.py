import pytest
import numpy as np
from actx.range_data import RECORDS,validate
from actx.blackbody_test import channels,FIELDS


def test_exact_partial_and_source_identity():
    spec=RECORDS['bb_equator']
    done=3124
    start=spec['start']+done
    stop=spec['start']+spec['bytes']-1
    h={'Content-Range':f"bytes {start}-{stop}/{spec['total']}",'Content-Length':str(spec['bytes']-done),
       'ETag':spec['etag']}
    validate(spec,done,206,h)
    for k,x in [('Content-Length','1440'),('ETag','other'),('Content-Encoding','gzip'),
                ('Content-Range',h['Content-Range'].replace(str(start),str(start-1)))]:
        with pytest.raises(ValueError):
            validate(spec,done,206,{**h,k:x})
    with pytest.raises(ValueError):
        validate(spec,done,200,h)


def test_units_and_differences():
    b=12.+np.arange(20.).reshape(4,5)
    v=np.stack([b-.2,b+1.,b-2.,b-1.75],axis=-1)
    fields=channels(b,v)
    for k,u in [('B_minus_T',.2),('cib4_minus_y4',3.),('y4_minus_triple',-.25)]:
        np.testing.assert_allclose(fields[...,FIELDS.index(k)],u)

