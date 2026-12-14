"""Z50. Bounded rebuild check of all five summaries in memory from the FITS images."""
from contextlib import ExitStack
import numpy as np
from . import microwave_extract as m
from .compact import signature


def run():
    t,data=m.collect()
    m.pr.check_inputs(m.x.FILES+m.MAPS)
    with ExitStack() as stack:
        masks,maps=m.images(stack)
        for k,d in enumerate(data):
            test=m.measure(t,k,masks,maps)
            m.validate(test,t,k)
            np.testing.assert_equal(list(test),list(d))
            for field,value in test.items():
                np.testing.assert_array_equal(value,d[field])
            digest=signature(*d.values())
            if digest!=signature(*test.values()):
                raise ArithmeticError('nonidentical reconstruction')
            print('native reconstruction',m.LABELS[k],digest,flush=True)


if __name__=='__main__':
    run()
