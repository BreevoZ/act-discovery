"""Z45b. Test catalog registration around a fixed digital mask.

The original and displaced disks share the same extracted sources. For every
analysis aperture the full shifted cap must fit in the extraction aperture.
"""
from pathlib import Path
import numpy as np
from . import astrometry_pairs as p, velocity_data as vd
from .compact import signature

g=p.geo
c=p.c
REFS=['native','north','west']
STEPS=dict(native=(0.,0.),north=(0.,.5),west=(.5,0.),both=(.5,.5),
      opposite=(-.5,-.5),minus_w=(-.5,.5),minus_n=(.5,-.5))
MODELS=[*STEPS,'fixed']
RF=60.


def locations(t,model):
    if isinstance(model,str) and model=='fixed':
        return g.destination(t.ra.values,t.dec.values,np.sqrt(2.)/4.,np.pi/4.)
    dx,dy=STEPS[model] if isinstance(model,str) else model
    return ((t.ra.to_numpy()-dx/120.)%360.,t.dec.to_numpy()+dy/120.)


def project(t,z,model):
    ra,dec=locations(t,model)
    u,v=p.positions(ra,dec)
    a,b=p.positions(t.ra.values,t.dec.values)
    if np.max(abs(g.vector(a,b,u,v)))*60.+RF>p.LIMIT-1.e-7:
        raise ValueError('shift leaves the original search area')
    k=z['center'],z['slot']
    if 'ra' in z:
        r,d=z['ra'],z['dec']
    else:
        vec=z['west']+1j*z['north']
        r,d=g.destination(a[k],b[k],abs(vec)/60.,np.angle(vec))
    offset=60.*g.vector(u[k],v[k],r,d)
    return dict(z,west=offset.real,north=offset.imag)


def optical_targets():
    t,_=c.components()
    area=(abs(t.lat)>20.)&(t.lon>.5)&(t.lon<179.5)
    use=(t['mask']=='S')&t.group.isin([*c.AXES,'diagonal','corner'])&(area|t.west)
    q=t[use].reset_index(drop=True)
    if not np.all(q.west==(q.lon>180.)):
        raise ValueError('disjoint study areas')
    return q


def extract(t,tag):
    c.x.pr.check_inputs([tag+'_ngc',tag+'_sgc'])
    a=vd.catalog(tag)
    i,s,j,w=p.pair(t.ra.values,t.dec.values,a.ra.values,a.dec.values)
    if not np.isfinite(w).all():
        raise ValueError('positions')
    return dict(center=i.astype(np.int32),slot=s.astype(np.int8),source=a.id.values[j],
        weight=a.weight.values[j],ra=a.ra.values[j],dec=a.dec.values[j])


def data(t,tag,read_only=True):
    if tag not in ['lrg','elg']:
        raise ValueError(tag)
    file=p.BASE/(tag+'_spectra.npz')
    if read_only and not file.exists():
        raise ValueError('run registration first')
    key=signature(Path(__file__),Path(c.__file__),Path(p.__file__),Path(g.__file__),
        Path(vd.__file__),Path(vd.weights.__code__.co_filename),
        c.x.pr.DATA/'checksums.json',tag,t.component.values,t.ra.values,t.dec.values)
    return c.x.pr.cached(file,key,lambda:extract(t,tag))


def score(z,n,sigma=14.,survey=False,unique=False,control=True,limit=RF):
    if not 0.<limit<=RF or not sigma>0.:
        raise ValueError('kernel')
    rt=np.hypot(z['west'],z['north'])
    use=rt<=limit
    i=z['center']
    slot=z['slot']
    if unique:
        h=i*(p.NCTRL+1)+slot
        count=np.bincount(h[use],minlength=n*(p.NCTRL+1))
        use&=count[h]==1
    value=np.exp(-.5*(rt/sigma)**2)
    if survey:
        value*=z['weight']
    w=value[use]
    on=slot[use]==0
    s=np.bincount(i[use],weights=w*on,minlength=n)
    bg=np.bincount(i[use],weights=w*~on,minlength=n)/p.NCTRL
    return np.column_stack([s-bg if control else s,s,bg])


def run():
    t=optical_targets()
    for tag in ['lrg','elg']:
        z=data(t,tag,False)
        print(tag,len(t),len(z['source']),len(np.unique(z['source'])),flush=True)
        pos=project(t,z,'native')
        if np.hypot(pos['west'],pos['north']).max()>p.LIMIT+1.e-7:
            raise ArithmeticError('bound')


if __name__=='__main__':
    run()
