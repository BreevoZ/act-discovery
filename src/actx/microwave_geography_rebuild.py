"""Bounded in-memory check for Z53b and Z54b, including cache digests."""
from contextlib import ExitStack
from astropy.io import fits
from astropy.wcs import WCS
from . import microwave_corner_pixel as p
from .microwave_center_rebuild import equal


def run():
    m=p.m
    m.pr.check_inputs(['sources4']+m.MAPS)
    with ExitStack() as stack:
        h=[stack.enter_context(fits.open(m.x.raw(k),memmap=True,
           do_not_scale_image_data=True))[0] for k in ['sources4']+m.MAPS]
        ref,w=WCS(h[0].header),WCS(h[1].header)
        img=[v.data for v in h[1:]]
        for tag in p.a.q.r.rp.TAGS:
            t,flag,old=p.f.read(tag)
            d=p.f.calculate(t,ref,w,img)
            equal('finite',tag,old,d)
            use=(t.x.values%3!=1)&(t.y.values%3!=1)
            corner=p.build(t[use].reset_index(drop=True),flag[use],
                {k:v[use] for k,v in d.items()},ref,w,img)
            equal('corner',tag,p.collect(tag)[2],corner)


if __name__=='__main__':
    run()
