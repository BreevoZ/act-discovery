"""Z51. Spherical derivatives of compact, normalized apertures in the native ACT maps."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from astropy.io import fits
from . import microwave_selection as q
from .compact import signature

m,s,h=q.m,q.s,q.h
RADII=np.array([1.5,2.,2.5])
SHIFTS=np.arange(-10,11)*1.5
BASE=m.BASE/'shift'
RATE=m.ARCMIN/60.
STEP=m.STEP
OUTCOMES=['level','west','north']


def offsets(index):
    return np.array([1.,0.,-1.])[np.asarray(index,dtype=int)%3]


def distance(beta,lat,dl):
    """Chord squared and west/north components of pixel unit vector at aperture."""
    co=np.cos(lat)
    p=2.*np.sin(.5*dl)**2
    t=4.*np.sin(.5*(lat-beta))**2+2.*np.cos(beta)*co*p
    dx=np.sin(dl)*co
    dy=np.sin(lat-beta)+co*np.sin(beta)*p
    return t,dx,dy


def box(col,row):
    """Rectangular guard followed by a fixed 3 arcmin spherical cap."""
    n=len(row)
    phi=(row+.5-7560.)*STEP
    a,b=np.mgrid[-7:8,-15:17]
    u=b.ravel()
    v=a.ravel()
    lat=phi[:,None]+STEP*v
    dl=STEP*(u-.5)
    d,_,_=distance(phi[:,None],lat,dl)
    inside=d<=4.*np.sin(1.5*m.ARCMIN)**2
    boundary=(abs(u-.5)>=15.)|(abs(v)>=7)
    if inside[:,boundary].any():
        raise ValueError('truncated support')
    j,k=np.nonzero(inside)
    if len(np.unique(j))!=n:
        raise ValueError('empty aperture')
    return dict(j=j,u=(col[j]+u[k])%m.NX,v=row[j]+v[k],
                phi=phi[j],lat=lat[j,k],dl=dl[k],area=np.cos(lat[j,k]))


def location(points,x,y):
    """x and y are westward RA and northward Dec displacements in arcseconds."""
    i=points['j']
    phi=points['phi']+RATE*y[i]
    return distance(phi,points['lat'],points['dl']-RATE*x[i])


def kernel(j,area,radius,geom):
    """Aperture mean and local directional derivatives per physical arcmin."""
    a,x,y=geom
    chord=4.*np.sin(.5*radius*m.ARCMIN)**2
    d=np.maximum(0.,1.-a/chord)
    norm=np.bincount(j,weights=area*d**4)
    if np.min(norm)<=0.:
        raise ArithmeticError('empty kernel')
    k=area*d**3/norm[j]
    w=k*d
    def diff(v):
        z=k*v*(8.*m.ARCMIN/chord)
        return z-w*np.bincount(j,weights=z)[j]
    return w,diff(x),diff(y)


def measure(points,x,y,images,radii=RADII,shifts=SHIFTS):
    """Rows by radius, trial displacement, image and level or gradient."""
    j=points['j']
    if np.max(radii)+np.sqrt(2.)*np.max(abs(shifts))/60.>=3.:
        raise ValueError('outside 3 arcmin footprint')
    out=np.empty((len(x),len(radii),len(shifts),len(images),3))
    for k,trial in enumerate(shifts):
        t=location(points,x*trial,y*trial)
        for ri,radius in enumerate(radii):
            pieces=kernel(j,points['area'],radius,t)
            for f,image in enumerate(images):
                for h,co in enumerate(pieces):
                    out[:,ri,k,f,h]=np.bincount(j,weights=co*image)
    if not np.isfinite(out).all():
        raise ArithmeticError('nonfinite measurement')
    return out


def records(t,flag):
    data=np.column_stack([s.rs.sky_blocks(t.ra.values,t.dec.values),
                          t.x.values%3,t.y.values%3,flag])
    return np.unique(data.astype(int),axis=0,return_inverse=True,return_counts=True)


def profiles(t,flag,images):
    group,j,n=records(t,flag)
    col=t.x.values.astype(int)
    row=t.y.values.astype(int)
    z=np.zeros((len(n),len(RADII),len(SHIFTS),len(images),3))
    order=np.argsort(row,kind='stable')
    for i in range(0,len(order),640):
        where=order[i:i+640]
        p=box(col[where],row[where])
        if p['v'].min()<0 or p['v'].max()>=m.NY:
            raise ValueError('uncovered fields')
        data=[im[p['v'],p['u']].astype(float)*scale for im,scale in zip(images,m.SCALES,strict=True)]
        measured=measure(p,offsets(col[where]),offsets(row[where]),data)
        np.add.at(z,j[where],measured)
    return dict(group=group,n=n,total=z)


def validate(t,flag,d):
    group,j,n=records(t,flag)
    np.testing.assert_array_equal(d['group'],group)
    np.testing.assert_array_equal(d['n'],n)
    z=d['total']
    assert z.shape==(len(n),len(RADII),len(SHIFTS),len(m.MAPS),3)
    fixed=(group[:,1:3]==1).all(axis=1)
    assert fixed.any()
    assert np.all(z[fixed]==z[fixed,:,:1])
    if not np.isfinite(z).all():
        raise ArithmeticError('nonfinite summary')


def sample(tag):
    t,data=m.collect()
    sel,counts=q.radio(t,tag)
    use=sel&data[0]['flags'][:,0]
    return t[use].reset_index(drop=True),counts['40'][use,0]>0


def collect(tag,read_only=True):
    t,flag=sample(tag)
    path=BASE/(tag+'.npz')
    if read_only and not path.exists():
        raise ValueError('run microwave_shift first')
    key=signature(Path(__file__),Path(q.__file__),Path(m.__file__),
          m.pr.DATA/'checksums.json',m.pr.DATA/'sources.json',tag,SHIFTS,RADII,m.MAPS,
          t[['component','x','y']].values,flag,s.rs.sky_blocks(t.ra.values,t.dec.values))
    def create():
        m.pr.check_inputs(m.MAPS)
        with ExitStack() as stack:
            maps=[]
            for name in m.MAPS:
                im=stack.enter_context(fits.open(m.x.raw(name),memmap=True))[0]
                m.grid(im.header,name)
                maps.append(im.data)
            d=profiles(t,flag,maps)
            validate(t,flag,d)
        return d
    d=m.pr.cached(path,key,create)
    validate(t,flag,d)
    if not read_only:
        print(tag,len(t),len(d['n']),path.stat().st_size,flush=True)
    return d


if __name__=='__main__':
    for survey in q.r.rp.TAGS:
        collect(survey,False)
