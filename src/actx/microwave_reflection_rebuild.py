"""Recreate the two A caches and four mirror-pair caches without disk duplication."""
from contextlib import ExitStack
from . import microwave_reflection_pixel as f
from .microwave_center_rebuild import equal


def run():
    m=f.m
    m.pr.check_inputs(m.x.FILES+m.MAPS)
    with ExitStack() as stack:
        masks,maps=m.images(stack)
        for tag in f.p.q.rp.TAGS:
            d=f.h.collect(tag)
            verify=f.h.reduce(d,masks,maps)
            equal('axis',tag,{k:d[k] for k in verify},verify)
            for kind in ['A','B']:
                x,z=f.collect(tag,kind)
                trial=f.reduce(x['position'],x['sgn'],masks,maps)
                equal('reflection',tag+kind,dict(value=z),trial)


if __name__=='__main__':
    run()
