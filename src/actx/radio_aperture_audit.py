"""Z60. Direct WCSLIB aperture validation and independent radio incidences."""
from contextlib import ExitStack
import numpy as np
from astropy.coordinates import angular_separation
from astropy.wcs import WCS
from astropy.io import fits
from . import radio_aperture as z,companion_mask_audit as p
from .microwave_center_rebuild import equal

d,u=z.d,z.p.u


def pixels(ra,dec,masks,maps):
    wcs=WCS(fits.getheader(u.x.raw('y4')))
    x,y=wcs.world_to_pixel_values(ra,dec)
    dv,du=np.mgrid[-12:13,-12:13]
    a=(np.floor(x[:,None]+.5).astype(int)+du.ravel())%43200
    b=np.floor(y[:,None]+.5).astype(int)+dv.ravel()
    r,f=wcs.pixel_to_world_values(a,b)
    dist=np.rad2deg(angular_separation(*[np.deg2rad(t) for t in (ra[:,None],dec[:,None],r,f)]))*60.
    area=np.cos(np.deg2rad(f))
    check=dist<=d.EDGE[-1]
    maskw=WCS(fits.getheader(u.x.raw('sources4')))
    xm,ym=maskw.world_to_pixel_values(r[check],f[check])
    np.testing.assert_allclose(ym,b[check]+.5,atol=1.e-7,rtol=0.)
    np.testing.assert_equal(np.rint(xm).astype(int)%43200,a[check])
    for y0 in [np.floor(ym).astype(int),np.ceil(ym).astype(int)]:
        pos=y0,a[check]
        if not ((masks[0][pos]>.99)&(masks[1][pos]==128)&(masks[2][pos]==128)).all():
            raise ValueError('unsafe')
    out=np.empty((len(x),4,3,2))
    for k,(im,scale) in enumerate(zip(maps,[1.e6,1.,1.e6,1.e6],strict=True)):
        v=scale*im[b,a].astype(float)
        for j,radius in enumerate(d.RADII):
            for h,ok in enumerate([dist<=radius,(dist>radius)&(dist<=radius*np.sqrt(2.))]):
                out[:,k,j,h]=(v*area*ok).sum(axis=1)/(area*ok).sum(axis=1)
    return out


def direct(t,cat,bits,peak,number):
    x,y=p.positions(t)
    results=p.scan(x.ravel(),y.ravel(),cat['ra'],cat['dec'],3.4)
    for i,(rows,r) in enumerate(results):
        key,k=divmod(i,9)
        mask=0
        edge=0.
        for j,hi in enumerate(d.EDGE):
            use=rows[(r>edge)&(r<=hi)] if j else rows[r<=hi]
            if len(use):
                mask+=1<<j
            if k==0:
                expected=cat['flux'][use].max(initial=0.)
                if number[key,j]!=len(use) or not np.isclose(peak[key,j],expected,rtol=1.e-6):
                    raise ValueError('count or maximum')
            edge=hi
        if mask!=bits[key,k]:
            raise ValueError('wrong incidence')


def run(rebuild=False):
    q,s,measure,g=z.inputs()
    if rebuild:
        equal('means','lrg',dict(means=measure),d.build(q))
        equal('proximity','lrg',g,z.p.build(q,s))
        return
    rng=np.random.default_rng(62104)
    x,y=z.p.flags(g)
    groups=[x&y,x&~y,y&~x,~(x|y),s['cluster_mas']<=600000,s['central_flux']>0.]
    i=np.unique(np.r_[np.concatenate([rng.choice(np.flatnonzero(f),64,replace=False) for f in groups]),
                 np.argsort(abs(q.ra.values-180.))[:32]])
    t=q.iloc[i]
    with ExitStack() as stack:
        masks,maps=d.im.images(stack)
        value=pixels(t.ra.values,t.dec.values,masks,maps)
    error=abs(value-measure[i])
    if error.max()>1.e-8:
        raise ArithmeticError('pixel audit')
    direct(t,z.p.raw(),g['mask'][i],g['peak'][i],g['number'][i])
    rows=[dict(map=name,positions=len(i),radio=9*len(i),max_error=error[:,k].max())
          for k,name in enumerate(d.MAPS)]
    d.write('audit',rows)
    print(rows,flush=True)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in ([],['--rebuild']):
        raise ValueError('arguments')
    run(len(sys.argv)==2)
