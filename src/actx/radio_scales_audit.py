"""Z120. Optional exact native replay of all nine radius pairs, with bounded memory."""
from contextlib import ExitStack
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.spatial import cKDTree

from . import radio_scales_sums as m


def run():
    m.b.pr.check_inputs(m.b.CAPS + m.b.LAYERS + m.d.MAPS)
    cat = m.z.p.raw()
    tree = cKDTree(m.z.o.rb.xyz(cat['ra'], cat['dec']))
    with ExitStack() as stack:
        masks, maps = m.d.im.images(stack)
        workers = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        for name in m.b.CAPS:
            table = m.z.position(name)
            for spec in m.pieces(name):
                start, k, _, _ = spec
                here = m.read(name, spec)
                sample = {key: a[k] for key, a in table.items()}
                code, powers = m.sample(sample, cat, tree, masks, maps, workers)
                np.testing.assert_array_equal(here['group'], code)
                np.testing.assert_array_equal(here['sums'], powers)
                print('native agreement', name, start, k.stop, flush=True)
            del table


if __name__ == '__main__':
    run()
