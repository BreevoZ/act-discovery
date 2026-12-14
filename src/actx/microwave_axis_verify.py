"""Direct checks of A eligibility, mask independence and measured exterior dipoles."""
from contextlib import ExitStack
import numpy as np
from astropy.wcs import WCS
from astropy.coordinates import angular_separation
from astropy.io import fits
from . import microwave_axis_pixel as h,microwave_exterior_verify as t

m=h.m


def eligible(x,y,u,v,ref,masks):
    dy,dx=np.mgrid[-12:13,-26:27]
    row=int(y)+dy
    col=(int(x)+dx)%m.NX
    a,b=np.deg2rad(ref.pixel_to_world_values(x,y))
    i,j=np.deg2rad(ref.pixel_to_world_values(u,v))
    ra,dec=np.deg2rad(ref.pixel_to_world_values(col,row))
    use=angular_separation(a,b,ra,dec)<5.*m.ARCMIN
    if np.any((row[use]<0)|(row[use]>=m.NY)):
        return False
    own=angular_separation(i,j,ra,dec)<2.97*m.ARCMIN
    key=row[use],col[use]
    f,s,q=masks
    return ((f[key]>.99)&(s[key]==128+own[use].astype(int))&(q[key]==128)).all()


def check(tag,d,ref,w,masks,maps):
    rng=np.random.default_rng(34654)
    out=[]
    for axis in [0,1]:
        valid=d['valid'].all(axis=1)&d['support']&d['sky']
        all_rows=np.flatnonzero(d['axis']==axis)
        x,y=d['site'][all_rows].T
        extremes=all_rows[[x.argmin(),x.argmax(),y.argmin(),y.argmax(),abs(x-21600).argmin()]]
        picks=[rng.choice(np.flatnonzero((d['axis']==axis)&(valid==v)),n,replace=False)
               for v,n in [(True,64),(False,24)]]
        idx=np.unique(np.concatenate([extremes,*picks]))
        worst=np.zeros(4)
        total=0
        distance=np.inf
        for j in idx:
            x,y=d['site'][j]
            u,v=d['u'][j],d['v'][j]
            assert eligible(x,y,u,v,ref,masks)==d['support'][j]
            z,flags,count,bound=t.independent(x,y,ref,w,masks,maps,4)
            distance=min(distance,bound)
            np.testing.assert_equal(flags[1],d['valid'][j])
            np.testing.assert_equal(count,d['pixels'][j])
            worst=np.maximum(worst,abs(z-d['profile'][j]).max(axis=(0,2)))
            total+=flags[1].sum()
        if distance<=3. or worst.max()>2.e-6:
            raise ValueError((distance,worst))
        out.append(dict(tag=tag,axis=['west','north'][axis],sites=len(idx),
             failed=(~valid[idx]).sum(),rings=4*len(idx),full=total,
             minimum=distance,**dict(zip(m.MAPS,worst))))
    return out


def run():
    m.pr.check_inputs(m.x.FILES+m.MAPS)
    out=[]
    with ExitStack() as stack:
        masks,maps=m.images(stack)
        ref,w=[WCS(stack.enter_context(fits.open(m.x.raw(k),memmap=True))[0].header)
               for k in ['sources4','y4']]
        for tag in h.q.rp.TAGS:
            out+=check(tag,h.collect(tag),ref,w,masks,maps)
    h.a.h.write('axis_audit',out)


if __name__=='__main__':
    run()
