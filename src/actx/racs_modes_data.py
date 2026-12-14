"""Z96. Signed cap moments and an independent native-WCS check on radio positions."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import angular_separation
from . import racs_modes as k,racs_survivor_pivot as p
from .compact import signature

b=p.b
d=b.d
im=d.d.d.im
pr=d.pr
PATH=d.PATH.with_name('epoch_modes.npz')


def sample():
    w,z=d.collect()
    w=b.enrich(w)
    a,_,_=p.sample(w,z,'north','clear10')
    i=a.index.values
    mask=d.d.clear(z['flags'][i],2)
    if len(i)!=2607 or not mask[:,0].all() or np.any(mask[:,1:5].sum(axis=1)<2):
        raise ValueError('Z95 selection')
    np.testing.assert_array_equal(a.r1,z['r1'][i])
    a=a.copy()
    a['clean']=(z['cluster'][i]>10.)&(z['xray'][i]>10.)
    return a.reset_index(drop=True),mask


def sum_modes(ra,dec,masks,maps,modes):
    i,u,v,x,area=k.layout(ra,dec)
    safe,clean=im.masks_at(masks,u,v)
    if not np.all(safe&clean):
        raise ValueError('unusable cap')
    weight=k.pixel_weights(x,area,i,len(ra),modes)
    field=np.empty((len(ra),len(maps),len(modes)))
    for j,(image,scale) in enumerate(zip(maps,im.SCALES,strict=True)):
        y=image[v,u].astype(float)*scale
        for h in range(len(modes)):
            field[:,j,h]=np.bincount(i,weight[:,h]*y)
    if not np.isfinite(field).all():
        raise ValueError('invalid cap moment')
    return field,len(i)


def independent(ra,dec,masks,maps,modes):
    """FITS sky conversion, angular separations and matrix sums on oversized boxes."""
    wcs=WCS(fits.getheader(pr.raw('y4')))
    maskw=WCS(fits.getheader(pr.raw('sources4')))
    x,y=wcs.world_to_pixel_values(ra,dec)
    dy,dx=np.mgrid[-23:24,-31:32]
    u=(np.floor(x[:,None]+.5).astype(int)+dx.ravel())%43200
    v=np.floor(y[:,None]+.5).astype(int)+dy.ravel()
    lon,lat=wcs.pixel_to_world_values(u,v)
    r=angular_separation(*map(np.deg2rad,[ra[:,None],dec[:,None],lon,lat]))/k.ARCMIN
    ok=r<=k.R
    if np.any(ok&((abs(dy.ravel())==23)|(abs(dx.ravel())==31))):
        raise ValueError('audit layout')
    mx,my=maskw.world_to_pixel_values(lon[ok],lat[ok])
    np.testing.assert_allclose(my,v[ok]+.5,atol=1.e-7,rtol=0.)
    np.testing.assert_array_equal(np.rint(mx).astype(int)%43200,u[ok])
    for j in [np.floor(my).astype(int),np.ceil(my).astype(int)]:
        loc=j,u[ok]
        if not ((masks[0][loc]>.99)&(masks[1][loc]==128)&(masks[2][loc]==128)).all():
            raise ValueError('audit mask')
    x=(np.sin(.5*r*k.ARCMIN)/np.sin(.5*k.R*k.ARCMIN))**2
    area=np.where(ok,np.cos(np.deg2rad(lat)),0.)
    taper=(1.-x)**2
    point=np.exp(-np.log(2.)*(r/.8)**2)
    field=np.empty((len(ra),len(maps),len(modes)))
    for h,mode in enumerate(modes.values()):
        base=np.polynomial.Legendre(mode.c,domain=[0.,1.])(x.clip(0.,1.))
        ratio=(area*base).sum(axis=1)/(area*taper).sum(axis=1)
        w=area*(base-ratio[:,None]*taper)
        norm=(w*point).sum(axis=1)
        for j,(image,scale) in enumerate(zip(maps,[1.e6,1.,1.e6,1.e6],strict=True)):
            value=np.where(ok,image[v,u].astype(float)*scale,0.)
            field[:,j,h]=(w*value).sum(axis=1)/norm
    return field


def build(a,valid):
    pr.check_inputs(d.a.e.FILES+d.MAPS)
    ra,dec=d.directions(a)
    u,v=ra.ravel(),dec.ravel()
    take=np.flatnonzero(valid)
    take=take[np.argsort(v[take],kind='stable')]
    out=np.zeros((len(u),4,3))
    modes=k.design()
    n=0
    rng=np.random.default_rng(962916)
    audit=np.unique(np.r_[take[:10],take[-10:],take[np.argsort(abs(u[take]-180.))[:10]],
                   rng.choice(take,126,replace=False)])
    discrepancy=np.zeros((4,3))
    with ExitStack() as stack:
        masks,maps=im.images(stack)
        for start in range(0,len(take),72):
            idx=take[start:start+72]
            y,count=sum_modes(u[idx],v[idx],masks,maps,modes)
            out[idx]=y
            n+=count
            if start%3600==0:
                print('caps',start+len(idx),len(take),flush=True)
        for start in range(0,len(audit),20):
            i=audit[start:start+20]
            val=independent(u[i],v[i],masks,maps,modes)
            discrepancy=np.maximum(discrepancy,abs(val-out[i]).max(axis=0))
            np.testing.assert_allclose(val,out[i],atol=2.e-7,rtol=1.e-8)
    return dict(r1=a.r1.values,r2=a.r2.values,valid=valid,field=out.reshape(*ra.shape,4,3),
                checked=np.array(len(audit)),pixels=np.array(n),error=discrepancy)


def version():
    return signature(d.version(),*[Path(q.__file__) for q in [k,b,p,im]],Path(__file__))


def validate(a,m,z):
    np.testing.assert_array_equal(a.r1,z['r1'])
    np.testing.assert_array_equal(a.r2,z['r2'])
    np.testing.assert_array_equal(m,z['valid'])
    y=z['field']
    if (y.shape!=(*m.shape,4,3) or not np.isfinite(y).all() or np.any(y[~m]!=0.) or
        int(z['checked'])<120 or int(z['pixels'])<m.sum()*1000 or
        not np.all(z['error']<1.e-6)):
        raise ValueError('map validation')


def collect(allow=False,rebuild=False):
    a,valid=sample()
    if not allow and not PATH.exists():
        raise ValueError('run racs_modes_data')
    z=pr.cached(PATH,version(),lambda:build(a,valid))
    validate(a,valid,z)
    if rebuild:
        other=build(a,valid)
        if list(z)!=list(other):
            raise ValueError('cache schema')
        for name in z:
            np.testing.assert_array_equal(other[name],z[name])
        print('verified caps',signature(*other.values()),flush=True)
    return a,z


def run(rebuild):
    a,z=collect(True,rebuild)
    if rebuild:
        return
    rows=[]
    for j,layer in enumerate(d.MAPS):
        for h,band in enumerate(k.BANDS):
            rows.append(dict(layer=layer,band=band,n=len(a),caps=z['valid'].sum(),
                        pixels=z['pixels'].item(),checked=z['checked'].item(),
                        error=z['error'][j,h],bytes=PATH.stat().st_size))
    k.write('audit',rows)
    print(rows[0],rows[5],flush=True)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in ([],['--rebuild']):
        raise ValueError('arguments')
    run('--rebuild' in sys.argv)
