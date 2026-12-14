"""Reconstruct Z55 on-target and off-target image caches without a new output tree."""
from . import microwave_label_pixel as p
from .microwave_center_rebuild import equal


def run():
    for tag in p.q.rp.TAGS:
        d=p.collect(tag)
        trial=p.build(tag,p.input_table(tag))
        equal('labels',tag,{k:d[k] for k in trial},trial)


if __name__=='__main__':
    run()
