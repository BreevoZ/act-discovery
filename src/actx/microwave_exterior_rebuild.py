"""Z56. Recheck exterior positional and displaced fits from the raw images."""
from contextlib import ExitStack
from . import microwave_exterior_pixel as e
from .microwave_center_rebuild import equal


def run():
    e.m.pr.check_inputs(e.m.x.FILES+e.m.MAPS)
    with ExitStack() as stack:
        masks,maps=e.m.images(stack)
        for tag in e.p.q.rp.TAGS:
            d=e.collect(tag)
            trial=e.reduce(d['site'],masks,maps)
            equal('exterior',tag,{k:d[k] for k in trial},trial)


if __name__=='__main__':
    run()
