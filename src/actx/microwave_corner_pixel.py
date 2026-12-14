"""Z54b. Direct WCS corners, reassignments and compact extensions of the scan."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from . import microwave_finite as f,microwave_corner as c
from .compact import signature

a,m,rs=f.a,f.m,f.rs
GRID=np.arange(-24,11)*1.5
ANCHOR=14
BASE=m.BASE/'corner'


def anchor(x):
    """Integer multiple of three shared by two neighboring classes."""
    y=x+(x%3==2).astype(int)
    if np.any(y%3!=0):
        raise ValueError('not B')
    return y


def alternate(x,y):
    """Offsets in coordinate arcseconds from the original half step."""
    for du in [0,-1]:
        for dv in [0,-1]:
            i,j=anchor(x)+du,anchor(y)+dv
            yield (i-x)*30.-15.*a.offsets(i),(j-y)*30.-15.*a.offsets(j)


def sample(tag):
    t,flag,d=f.read(tag)
    k=(t.x.values%3!=1)&(t.y.values%3!=1)
    return t[k].reset_index(drop=True),flag[k],{k1:v[k] for k1,v in d.items()}


def build(t,flag,old,ref,w,img):
    col,row=t.x.values.astype(int),t.y.values.astype(int)
    cell=rs.sky_blocks(t.ra.values,t.dec.values)
    groups,j,count=np.unique(np.column_stack([cell,flag]),axis=0,return_inverse=True,return_counts=True)
    total=np.zeros((len(count),len(GRID),4,2))
    point=np.zeros((len(t),4,2))
    where=np.zeros((len(t),2))
    order=np.argsort(row,kind='stable')
    diff=np.zeros((2,4))
    assert GRID[ANCHOR]==-15. and GRID[24]==0. and GRID[29]==7.5
    for i in range(0,len(t),320):
        k=order[i:i+320]
        x,y=col[k],row[k]
        p=a.box(x,y)
        maps=[v[p['v'],p['u']].astype(float)*s for s,v in zip(m.SCALES,img,strict=True)]
        z=a.measure(p,a.offsets(x),a.offsets(y),maps,radii=np.array([2.]),
                    shifts=GRID)[:,0,:,:,1:]
        delta=abs(z[:,[24,29]]-old['gradient'][k])
        diff[0]=np.maximum(diff[0],delta.max(axis=(0,1,3)))
        np.add.at(total,j[k],z)
        lon,lat=ref.pixel_to_world_values(anchor(x)%43200,anchor(y))
        where[k]=np.column_stack([lon%360.,lat])
        # Corner derived from integer positions in the mask WCS. The finite
        # derivative only needs pixels within 2.361' of the original position.
        ra,dec,idx,pix=f.fields(x,y,w,ref)
        v=[s*im[idx].astype(float) for s,im in zip(m.SCALES,img,strict=True)]
        corner=f.evaluate(np.deg2rad(lon),np.deg2rad(lat),pix,v)
        for dx,dy in alternate(x,y):
            ux=(np.rad2deg(ra)-dx/3600.-lon+180.)%360.-180.
            uy=np.rad2deg(dec)+dy/3600.-lat
            np.testing.assert_allclose(ux,0.,atol=2.e-10)
            np.testing.assert_allclose(uy,0.,atol=2.e-10)
            np.testing.assert_array_equal(dx,-15.*a.offsets(x))
            np.testing.assert_array_equal(dy,-15.*a.offsets(y))
        diff[1]=np.maximum(diff[1],abs(z[:,ANCHOR]-corner).max(axis=(0,2)))
        point[k]=corner
    if not np.isfinite(total).all() or not np.isfinite(diff).all() or diff.max()>1.e-5:
        raise ValueError(('direct WCS derivative errors',diff))
    return dict(position=where,corner=point,group=groups,count=count,total=total,diff=diff)


def reconstruct(t,flag,d):
    m.pr.check_inputs(['sources4']+m.MAPS)
    with ExitStack() as stack:
        h=[stack.enter_context(fits.open(m.x.raw(k),memmap=True,
           do_not_scale_image_data=True))[0] for k in ['sources4']+m.MAPS]
        m.x.grid(h[0].header)
        for item,k in zip(h[1:],m.MAPS,strict=True):
            m.grid(item.header,k)
        return build(t,flag,d,WCS(h[0].header),WCS(h[1].header),[v.data for v in h[1:]])


def collect(tag,read_only=True):
    t,flag,d=sample(tag)
    key=signature(Path(__file__),Path(f.__file__),Path(a.__file__),m.pr.DATA/'checksums.json',
             m.pr.DATA/'sources.json',tag,m.MAPS,GRID,t[['component','x','y']].values,flag,d['gradient'])
    path=BASE/(tag+'.npz')
    if read_only and not path.exists():
        raise ValueError('run microwave_corner_pixel first')
    out=m.pr.cached(path,key,lambda:reconstruct(t,flag,d))
    if not read_only:
        print(tag,len(t),path.stat().st_size,out['diff'],flush=True)
    return t,flag,out


def run():
    rows=[]
    for tag in a.q.r.rp.TAGS:
        t,flag,d=collect(tag,False)
        for k,name in enumerate(m.MAPS):
            rows.append(dict(tag=tag,map=name,fields=len(t),sites_compared=4*len(t),
              overlap_error=d['diff'][0,k],corner_error=d['diff'][1,k]))
    a.h.write('corner_pixel',rows)


if __name__=='__main__':
    run()
