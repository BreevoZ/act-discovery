"""Independent spherical WCS and dictionary lookup for actual mirror pairs."""
from contextlib import ExitStack
import numpy as np
from astropy.coordinates import angular_separation,position_angle
from astropy.io import fits
from astropy.wcs import WCS
from . import microwave_reflection_pixel as f

m=f.m


def sky(origin,ref,longitude,latitude):
    a,b=np.deg2rad(ref.pixel_to_world_values(origin[0]%43200,origin[1]))
    radius=angular_separation(a,b,longitude,latitude)*10800./np.pi
    radius=np.where(abs(radius*2.-np.rint(radius*2.))<1.e-9,np.rint(radius*2.)/2.,radius)
    angle=position_angle(a,b,longitude,latitude).radian
    return radius,-np.sin(angle),np.cos(angle)


def reference(site,sgn,ref,w,maps):
    y,x=np.mgrid[-20:21,-42:43]
    col=((x+int(site[0]))%43200).ravel()
    row=(y+int(site[1])).ravel()
    lon,lat=np.deg2rad(w.pixel_to_world_values(col,row))
    r=sky(site,ref,lon,lat)[0]
    take=(r>=4.)&(r<8.)
    u,v,a,b=[q[take] for q in (col,row,lon,lat)]
    values=1.e6*(maps[0][v,u].astype(float)-maps[2][v,u].astype(float))
    temp=maps[1][v,u].astype(float)
    skypos=list(zip(u,v,strict=True))
    loc={point:j for j,point in enumerate(skypos)}
    out=np.empty((3,4,2,3))
    for j,shift in enumerate([-1,0,1]):
        trial=site+.5*shift*sgn
        r,west,north=sky(trial,ref,a,b)
        for axis,template in enumerate([west,north]):
            pairs=[]
            for k,(col,row) in enumerate(skypos):
                partner=(((int(2*trial[0])-col)%43200,row) if axis==0
                         else (col,int(2*trial[1])-1-row))
                index=loc.get(partner,-1)
                if index>k:
                    pairs.append([k,index])
            i,h=np.array(pairs).T
            for ix,low in enumerate(f.LOW):
                sel=(r>=low)&(r<low+1.)
                ok=sel[i]&sel[h]
                l,z=i[ok],h[ok]
                weight=(np.cos(b[l])*np.cos(b[z]))**.25
                basis=weight*(template[l]-template[z])
                ys=np.column_stack([weight*(image[l]-image[z]) for image in [values,temp]])
                coeff=np.linalg.lstsq(basis[:,None],ys,rcond=None)[0][0]
                out[j,ix,axis]=coeff[0],coeff[1],len(l)
    return out


def run():
    m.pr.check_inputs(m.x.FILES+m.MAPS)
    out=[]
    with ExitStack() as stack:
        _,maps=m.images(stack)
        ref,w=[WCS(stack.enter_context(fits.open(m.x.raw(k),memmap=True))[0].header)
               for k in ['sources4','y4']]
        for tag in f.p.q.rp.TAGS:
            for kind in ['A','B']:
                d,v=f.collect(tag,kind)
                x,y=d['position'].T
                keep=[x.argmin(),x.argmax(),y.argmin(),y.argmax(),abs(x-21600).argmin()]
                check=np.unique(np.r_[keep,np.random.default_rng(8058).choice(len(x),32,replace=False)])
                test=np.array([reference(d['position'][i],d['sgn'][i],ref,w,maps) for i in check])
                compare=v[check][...,[0,1,4]]
                np.testing.assert_equal(test[...,2],compare[...,2])
                peak=abs(test-compare).max(axis=(0,1,2,3))
                if peak.max()>=1.e-6:
                    raise ValueError(('reflection mismatch',peak))
                out.append(dict(tag=tag,group=kind,fields=len(check),fits=test[...,0].size,
                       difference=peak[0],temperature=peak[1]))
    f.a.h.write('reflection_audit',out)


if __name__=='__main__':
    run()
