"""Z63. Independent pixel and radio tally, plus all signed summary checks."""
from contextlib import ExitStack
from math import comb
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord,angular_separation
from astropy.io import fits
from astropy.wcs import WCS
from . import radio_uniform_sums as s,companion_mask_audit as p
from .microwave_center_rebuild import equal

b,d,o=s.b,s.d,s.o


def inclusion(area,half,images):
    rng=np.random.default_rng(69834+b.AREAS.index(area)*2+half)
    v=b.collect(area,half)
    ra,dec=b.points(area,half)
    idx=np.r_[rng.choice(len(ra),670,replace=False),np.argsort(abs(ra-180.))[:28],
                     np.argsort(dec)[:30],np.argsort(dec)[-30:]]
    x,y=ra[idx],dec[idx]
    keep=abs(SkyCoord(x,y,unit='deg').galactic.b.deg)>20.
    for j,(name,im) in enumerate(zip(b.b.LAYERS,images,strict=True)):
        w=WCS(fits.getheader(o.raw(name)))
        radius=16. if j==0 else 3.7
        center=w.world_to_pixel_values(x,y)[1]
        keep&=(center>=2.*radius)&(center<=im.shape[0]-1.-2.*radius)
        q=np.flatnonzero(keep)
        for pos in range(0,len(q),42):
            i=q[pos:pos+42]
            keep[i[p.direct(x[i],y[i],im,w,radius,cover=j==0)[1]]]=False
    np.testing.assert_equal(np.unpackbits(v['bits'])[idx],keep)
    return len(idx),keep.sum()


def pixels(ra,dec,masks,maps):
    wcs=WCS(fits.getheader(o.raw('y4')))
    x,y=wcs.world_to_pixel_values(ra,dec)
    dv,du=np.mgrid[-12:13,-23:24]
    a=(np.floor(x[:,None]+.5).astype(int)+du.ravel())%43200
    l=np.floor(y[:,None]+.5).astype(int)+dv.ravel()
    r,f=wcs.pixel_to_world_values(a,l)
    dist=60.*np.rad2deg(angular_separation(*map(np.deg2rad,[ra[:,None],dec[:,None],r,f])))
    area=np.cos(np.deg2rad(f))
    use=dist<=d.EDGE[-1]
    if np.any(use&((abs(dv.ravel())==12)|(abs(du.ravel())==23))):
        raise ArithmeticError('insufficient audit width')
    maskw=WCS(fits.getheader(o.raw('sources4')))
    xm,ym=maskw.world_to_pixel_values(r[use],f[use])
    np.testing.assert_allclose(ym,l[use]+.5,atol=1.e-7,rtol=0.)
    np.testing.assert_equal(np.rint(xm).astype(int)%43200,a[use])
    for y0 in [np.floor(ym).astype(int),np.ceil(ym).astype(int)]:
        pos=y0,a[use]
        if not ((masks[0][pos]>.99)&(masks[1][pos]==128)&(masks[2][pos]==128)).all():
            raise ValueError('masked')
    out=np.empty((len(ra),4,3,2))
    for k,(im,scale) in enumerate(zip(maps,[1.e6,1.,1.e6,1.e6],strict=True)):
        v=scale*im[l,a].astype(float)
        for j,radius in enumerate(d.RADII):
            for h,ok in enumerate([dist<=radius,(dist>radius)&(dist<=radius*np.sqrt(2.))]):
                out[:,k,j,h]=(v*area*ok).sum(axis=1)/(area*ok).sum(axis=1)
    return out


def radial(hits,radius,cat,threshold=0.):
    j,r=hits
    if threshold>0.:
        r=r[cat['flux'][j]>=threshold]
    disk=(r<=radius).sum()
    union=(r<=radius*np.sqrt(2.)).sum()
    return [int(disk),int(union-disk),int(union)]

def compare(name,t,ref,masks,maps):
    ra,dec=t['ra'],t['dec']
    obs=s.compute(name,t,ref,masks,maps)
    sites=SkyCoord(ra,dec,unit='deg')
    cat=ref[name][1]
    def hits(coord,radio):
        return p.scan(coord.ra.deg,coord.dec.deg,radio['ra'],radio['dec'],3.4)
    match=[hits(q,cat) for q in [sites,sites.directional_offset_by(270.*u.deg,12.*u.arcmin),
                                        sites.directional_offset_by(90.*u.deg,12.*u.arcmin)]]
    nvss=ref['north'][1]
    cross=hits(sites,nvss) if name=='south' else None
    y=pixels(ra,dec,masks,maps)
    keys,idx=np.unique(t['group'],return_inverse=True)
    np.testing.assert_equal(keys,obs['group'])
    expected={k:np.zeros_like(v) for k,v in obs.items() if k!='group'}
    for i,q in enumerate(idx):
        for m in range(len(s.CASES)):
            j=m if m<3 else 1
            radius=d.RADII[j]
            slot=m-2 if m in [3,4] else 0
            lim=s.LIMITS[m-5] if m>=5 else 0
            counts=radial(match[slot][i],radius,cat,lim)
            row=np.r_[1.,y[i,:,j].ravel()]
            for k,n in enumerate([0]+counts):
                if n==0:
                    expected['cuts'][q,m,k]+=row
            if m<3:
                fields=np.r_[1.,y[i,:,j,0]-y[i,:,j,1]]
                for k,n in enumerate(counts):
                    weights=[1,n,comb(n,2),comb(n,3),comb(n,4),n==0,n==1,n==2,.75**n,.5**n,.25**n]
                    expected['moments'][q,j,k]+=np.outer(weights,fields)
            if name=='south' and dec[i]>=-39.5 and (m==1 or lim==20):
                other=radial(cross[i],radius,nvss,lim)
                for k,(x,both) in enumerate(zip(counts,other,strict=True)):
                    event=int(x>0)+2*int(both>0)
                    expected['overlap'][q,int(lim==20),k,event]+=row
    result={}
    for key,w in expected.items():
        np.testing.assert_allclose(w,obs[key],atol=1.e-8,rtol=0.)
        result[key]=np.max(abs(w-obs[key]))
    return result


def run(rebuild=False):
    b.pr.check_inputs(b.b.LAYERS+d.MAPS)
    ref={name:s.h.catalog(name) for name in b.AREAS}
    rng=np.random.default_rng(808793)
    out=[]
    with ExitStack() as stack:
        masks,maps=d.im.images(stack)
        for name in b.AREAS:
            for half in [0,1]:
                t=b.position(name,half)
                if rebuild:
                    # Match pr.cached's conversion of the coordinate digest string to a scalar array.
                    fresh={k:np.asarray(v) for k,v in b.selection(name,half).items()}
                    equal(name,'mask'+str(half),b.collect(name,half),fresh)
                    for start,k,path in s.chunks(name,half):
                        current=s.fetch(name,half,start,path)
                        part={j:v[k] for j,v in t.items()}
                        equal(name,str(half)+'_'+str(start),current,s.compute(name,part,ref,masks,maps))
                else:
                    count,valid=inclusion(name,half,masks)
                    idx=np.unique(np.r_[rng.choice(len(t['ra']),240,replace=False),
                              np.argsort(abs(t['ra']-180.))[:24],np.arange(32),np.arange(len(t['ra'])-32,len(t['ra']))])
                    sub={j:v[idx] for j,v in t.items()}
                    res=compare(name,sub,ref,masks,maps)
                    out.append(dict(area=name,half=half,sampled=count,valid=valid,positions=len(idx),
                                    min_dec=sub['dec'].min(),max_dec=sub['dec'].max(),**res))
                del t
    if not rebuild:
        b.write('audit',out)
        print(out,flush=True)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in ([],['--rebuild']):
        raise ValueError('arguments')
    run('--rebuild' in sys.argv)
