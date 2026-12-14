"""Z56. Independent WCS, position angles, bracketing and square-root weighted SVD."""
from contextlib import ExitStack
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import angular_separation,position_angle
from . import microwave_exterior_pixel as e

m=e.m


def independent(x,y,ref,w,masks,maps,nring):
    dy,dx=np.mgrid[-26:26,-59:60]
    ra,dec=np.deg2rad(ref.pixel_to_world_values(x,y))
    v=int(y)+dy
    u=(int(x)+dx)%43200
    lon,lat=np.deg2rad(w.pixel_to_world_values(u,v))
    r=angular_separation(ra,dec,lon,lat)*10800./np.pi
    # Single-axis sites can coincide exactly with integer meridian radii.
    if y%1==.5:
        r=np.where(u==x,abs(v+.5-y)/2.,r)
    take=(r>=4.)&(r<4.+nring)
    if np.any(take&((abs(dy+.5)>24.)|(abs(dx)>57))):
        raise ValueError('window boundary')
    lon,lat,v,u,r=[t[take] for t in [lon,lat,v,u,r]]
    col,row=ref.world_to_pixel_values(np.rad2deg(lon),np.rad2deg(lat))
    np.testing.assert_allclose((col-u+21600.)%43200.-21600.,0.,atol=1.e-9)
    np.testing.assert_allclose(row,v+.5,atol=1.e-9,rtol=0.)
    angle=position_angle(ra,dec,lon,lat).radian
    sky=np.ones(len(v),bool)
    free=sky.copy()
    mindist=np.pi
    f,s,i=masks
    for bracket in (np.floor(row),np.ceil(row)):
        ij=bracket.astype(int),np.rint(col).astype(int)%43200
        good=(ij[0]>=0)&(ij[0]<10320)
        sky&=good
        idx=ij[0][good],ij[1][good]
        sky[good]&=(f[idx]>.99)&(i[idx]==128)
        free[good]&=s[idx]==128
        phi,beta=np.deg2rad(ref.pixel_to_world_values(ij[1],ij[0]))
        for a in ((0,-1) if x%1==0. else (-.5,)):
            for b in ((0,-1) if y%1==0. else (-.5,)):
                q,t=np.deg2rad(ref.pixel_to_world_values((x+a)%43200,y+b))
                mindist=min(mindist,angular_separation(q,t,phi,beta).min())
    out=np.zeros((nring,4,4))
    counts=np.zeros(nring,int)
    status=np.ones((2,nring),bool)
    for k in range(nring):
        z=(r>=4+k)&(r<5+k)
        counts[k]=z.sum()
        status[:,k]=sky[z].all(),(sky[z]&free[z]).all()
        if status[1,k]:
            weight=np.sqrt(np.cos(lat[z]))[:,None]
            design=np.stack([np.ones(counts[k]),r[z]-4.5-k,-np.sin(angle[z]),np.cos(angle[z])],axis=1)
            image=np.column_stack([im[v[z],u[z]].astype(float) for im in maps])*m.SCALES
            out[k]=np.linalg.lstsq(design*weight,image*weight,rcond=None)[0].T
    return out,status,counts,mindist*10800./np.pi


def examples(d):
    y,x=np.divmod(d['site'],m.NX)
    v=d['valid'][:,:4].all(axis=1)
    extra=[]
    for z in [x,y,abs(x-21600)]:
        extra.extend([z.argmin(),z.argmax()])
    rng=np.random.default_rng(684)
    return np.unique(np.r_[extra,rng.choice(np.where(v)[0],96,replace=False),
                               rng.choice(np.where(~v)[0],32,replace=False)])


def check(tag,d,ref,w,masks,maps):
    idx=examples(d)
    out=[]
    for j,(a,b) in enumerate(e.OFF):
        n=8 if j==0 else 4
        worst=np.zeros(4)
        distance=np.inf
        total=full=0
        for k in idx if j==0 else idx[:24]:
            y,x=divmod(int(d['site'][k]),43200)
            x,y=(x+a)%43200,y+b
            if y<0 or y>=10320:
                if d['available'][k,j-1].any():
                    raise ValueError('partial control')
                continue
            z,flags,count,edge=independent(x,y,ref,w,masks,maps,n)
            if j==0:
                np.testing.assert_equal(count,d['pixels'][k])
                np.testing.assert_equal(flags[0],d['sky'][k])
                np.testing.assert_equal(flags[1],d['valid'][k])
                diff=z-d['profile'][k]
            else:
                np.testing.assert_equal(flags[1],d['available'][k,j-1])
                diff=z[:,:,2:]-d['control'][k,j-1]
            worst=np.maximum(worst,abs(diff).max(axis=(0,2)))
            distance=min(edge,distance)
            total+=len(count)
            full+=flags[1].sum()
        if worst.max()>2.e-6 or distance<=3.:
            raise ArithmeticError((worst,distance))
        out.append(dict(tag=tag,slot=j,rings=total,full=full,minimum=distance,
                    **dict(zip(m.MAPS,worst))))
    return out


def run():
    m.pr.check_inputs(m.x.FILES+m.MAPS)
    out=[]
    with ExitStack() as stack:
        masks,maps=m.images(stack)
        ref,w=[WCS(stack.enter_context(fits.open(m.x.raw(k),memmap=True))[0].header)
               for k in ['sources4','y4']]
        for tag in e.p.q.rp.TAGS:
            out+=check(tag,e.collect(tag),ref,w,masks,maps)
            print(tag,out[-5],flush=True)
    e.a.h.write('exterior_audit',out)


if __name__=='__main__':
    run()
