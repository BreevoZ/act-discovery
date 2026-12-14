"""Z50. Independent FITS WCS, angular distances and geographic comparisons."""
from contextlib import ExitStack
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import angular_separation,position_angle
from . import microwave as main

m=main.m


def targets(t,data,rng):
    """Random draws plus boundaries in RA, Dec and selection."""
    index=list(rng.choice(len(t),256,replace=False))
    for v in [t.x,t.y]:
        order=np.argsort(v.values)
        index.extend(order[:8])
        index.extend(order[-8:])
    for flag in data['flags'].T:
        for keep in [flag,~flag]:
            available=np.flatnonzero(keep)
            index.extend(rng.choice(available,min(12,len(available)),replace=False))
    return np.unique(index)


def support(u,v,arrays):
    inside=(v>=0)&(v<=arrays[0].shape[0]-1)
    y=np.clip(v,0,arrays[0].shape[0]-1)
    f,s,i=arrays
    ok=inside&(f[y,u]>.99)&(i[y,u]==128)
    return ok,ok&(s[y,u]==128)


def polar(ra,dec,lon,lat):
    angles=np.deg2rad([ra,dec])
    u,v=np.deg2rad(lon),np.deg2rad(lat)
    r=np.rad2deg(angular_separation(*angles,u,v))*60.
    ang=position_angle(*angles,u,v).rad
    return r,-np.sin(ang),np.cos(ang)


def one(u,v,arrays,maps,w,ref):
    """Larger fixed box. Science and mask transformation via astropy."""
    ra,dec=ref.pixel_to_world_values(u+.5,v+.5)
    xx,yy=w.world_to_pixel_values(ra,dec)
    err=max(abs((xx-u-.5+21600.)%43200.-21600.),abs(yy-v))
    dy,dx=np.mgrid[-20:21,-44:46]
    row=v+dy
    col=(u+dx)%43200
    lon,lat=w.pixel_to_world_values(col,row)
    rad,west,north=polar(ra,dec,lon,lat)
    k=rad<=8.
    if np.any(k[[0,-1]]) or np.any(k[:,[0,-1]]):
        raise ValueError('reference cap coverage')
    row,col,lon,lat,rad,west,north=[q[k] for q in [row,col,lon,lat,rad,west,north]]
    x,y=ref.world_to_pixel_values(lon,lat)
    mu=np.rint(x).astype(int)%43200
    np.testing.assert_array_equal(mu,col)
    np.testing.assert_allclose(y,row+.5,atol=2.e-9,rtol=0.)
    lo,hi=[support(mu,fn(y).astype(int),arrays) for fn in [np.floor,np.ceil]]
    safe=lo[0]&hi[0]
    clean=lo[1]&hi[1]
    core=safe[rad<=3.].all()
    outer=clean[rad>4.].all()
    flags=[core,core and outer,clean[rad<=3.].all(),outer,core and safe[rad>4.].all(),
           core and clean[rad>3.5].all()]
    z=np.stack([image[np.clip(row,0,len(image)-1),col].astype(float) for image in maps],axis=1)
    z*=np.array([1.e6,1.,1.e6,1.e6])
    z[~safe]=0.
    a=np.cos(np.deg2rad(lat))
    def mean(use):
        return np.average(z[use],weights=a[use],axis=0)
    inner=mean(rad<=1.)-mean((rad>2.)&(rad<=3.))
    edge=mean((rad>4.)&(rad<=5.))-mean(rad>7.)
    q=rad<=1.5
    diff=z[q]-mean(q)
    def dip(k):
        return 2.*np.average(diff*k[q,None],axis=0,weights=a[q])
    ring=np.array([mean((rad>j/2.)&(rad<=(j+1)/2.)) for j in range(16)]).T
    return flags,np.column_stack([inner,edge,dip(west),dip(north)]),ring,err


def check_maps(t,data):
    rng=np.random.default_rng(1504491)
    summary=[]
    m.pr.check_inputs(m.x.FILES+m.MAPS)
    with ExitStack() as stack:
        inputs=[stack.enter_context(fits.open(m.x.raw(name),memmap=True,
                do_not_scale_image_data=True))[0] for name in m.x.FILES+m.MAPS]
        ref,w=[WCS(inputs[j].header) for j in (0,3)]
        arrays=[h.data for h in inputs]
        for k,d in enumerate(data):
            a,b=m.OFFSETS[k]
            ids=targets(t,d,rng)
            errors=[]
            for j in ids:
                col=(int(t.x.values[j])+a)%43200
                row=int(t.y.values[j])+b
                if not 0<=row<10320:
                    assert not d['flags'][j].any()
                    continue
                flag,value,profile,err=one(col,row,arrays[:3],arrays[3:],w,ref)
                np.testing.assert_array_equal(flag,d['flags'][j])
                test=abs(value-d['value'][j])
                p=np.max(abs(profile-d['radial'][j])) if k==0 else 0.
                errors.append([err,test[:,0].max(),test[:,1].max(),test[:,2:].max(),p])
            peak=np.max(errors,axis=0)
            if np.max(peak)>1.e-6:
                raise ArithmeticError('large discrepancies '+str(peak))
            summary.append(dict(case=m.LABELS[k],requested=len(ids),checked=len(errors),
                    grid_error=peak[0],core_error=peak[1],edge_error=peak[2],dipole_error=peak[3],
                    profile_error=peak[4] if not k else np.nan))
    return summary


def balanced(k,z,val,levels):
    """Independent group means on the complete analysis selection."""
    df=pd.DataFrame(dict(region=k,group=z,value=val))
    groups=df.groupby(['region','group']).value.agg(['mean','size']).unstack()
    p,q=levels
    use=groups['size'][[p,q]].notna().all(axis=1)
    g=groups.loc[use]
    w=1./(1./g['size'][p]+1./g['size'][q])
    return np.average(g['mean'][p]-g['mean'][q],weights=w)


def check_means(t,d):
    # Use the project cell memberships, then independent groupby arithmetic.
    sky=main.s.rs.sky_blocks(t.ra.values,t.dec.values)
    col,row=t.x.values%3,t.y.values%3
    ab=(col==1)|(row==1)
    old=pd.read_csv(main.OUT/'microwave_test.csv')
    result=[]
    for j,name in enumerate(m.MAPS[:2]):
        z=d['value'][:,j,:]
        c=d['flags'][:,0]
        e=d['flags'][:,1]
        mean=dict(core_AB=balanced(sky[c],ab[c].astype(int),z[c,0],[1,0]),
                  edge_AB=balanced(sky[e],ab[e].astype(int),z[e,1],[1,0]),
                  edge_mean=z[e,1].mean(),radial=.5*(balanced(sky[c],col[c],z[c,2],[0,2])+
                                                   balanced(sky[c],row[c],z[c,3],[0,2])))
        for label,value in mean.items():
            y=old.loc[(old['map']==name)&(old.test==label),'value'].item()
            np.testing.assert_allclose(value,y,atol=1.e-10,rtol=0.)
            result.append(dict(map=name,test=label,independent=value,stored=y,error=value-y))
    return result


def run():
    t,data=m.collect()
    result=check_maps(t,data)
    print(pd.DataFrame(result).to_string(index=False))
    main.write('reference',result)
    main.write('reference_means',check_means(t,data[0]))


if __name__=='__main__':
    run()
