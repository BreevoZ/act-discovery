"""Z60. Disk and annulus means on clear native ACT DR6.02 pixels."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
import pandas as pd
from . import companion_retention_data as a,microwave_extract as im
from .compact import signature,write_csv

o,u=a.o,a.u
BASE=o.BASE/'radio_aperture'
PATH=BASE/'pixels.npz'
RADII=np.array([1.2,2.1,2.4])
EDGE=np.sort(np.r_[RADII,RADII*np.sqrt(2.)])
MAPS=im.MAPS
MAIN=1


def write(key,rows):
    write_csv(o.ROOT/'results'/('radio_aperture_'+key+'.csv'),pd.DataFrame(rows))


def selected():
    q,s,g,v=a.inputs()
    keep=(g['mask'][:,0]&12)==0
    if EDGE[-1]+.25>=u.RADIUS:
        raise ArithmeticError('clearance')
    tab=q[keep].reset_index(drop=True)
    env={k:j[keep] for k,j in s.items()}
    env['cluster_mas']=v['mas'][keep]
    env['nvss']=g['nvss'][keep]
    mutual=(v['slot']==0)&(v['dist']<=10.)&v['win']
    x=np.zeros(len(q),float)
    x[v['row'][mutual]]=v['flux'][mutual]
    env['central_flux']=x[keep]
    return tab,env


def bins():
    """One-based angular bin indices for disks, followed by their outer boundaries."""
    return np.searchsorted(EDGE,RADII)+1,np.searchsorted(EDGE,np.sqrt(2.)*RADII)+1


def layout(ra,dec):
    """Exact spherical cap test in a padded box. Column addresses wrap."""
    if np.any(abs(dec)>35.):
        raise ValueError('unexpected declination')
    x=((21600.-120.*ra)%im.NX)[:,None]
    y=(7559.5+120.*dec)[:,None]
    du=np.arange(-9,10)[None,:]
    dv=np.arange(-8,9)[None,:]
    if (2.*np.arcsin(np.sin(EDGE[-1]*im.ARCMIN/2.)/np.cos(np.deg2rad(36.)))>
        8.5*im.STEP or EDGE[-1]>7.5*.5):
        raise ArithmeticError('pixel box too small')
    col=np.rint(x).astype(int)+du
    row=np.rint(y).astype(int)+dv
    lon=np.sin(.5*im.STEP*(col-x))**2
    lat=np.sin(.5*im.STEP*(row-y))**2
    pixel_cos=np.cos(im.STEP*(row-7559.5))
    term=np.cos(np.deg2rad(dec))[:,None]*pixel_cos
    hav=lat[:,:,None]+term[:,:,None]*lon[:,None,:]
    lim=np.sin(.5*EDGE*im.ARCMIN)**2
    i,r,c=np.nonzero(hav<=lim[-1])
    edge=np.searchsorted(lim,hav[i,r,c])
    return i,col[i,c]%im.NX,row[i,r],edge,pixel_cos[i,r]


def measure(n,which,edge,area,images):
    """Area averages in each disk and independent annulus. No smoothing."""
    code=which*len(EDGE)+edge
    def tally(w):
        return np.bincount(code,weights=w,minlength=n*len(EDGE)).reshape(n,len(EDGE))
    weights=tally(area)
    if (weights<=0.).any():
        raise ArithmeticError('empty radial bin')
    lo,hi=bins()
    norm=np.cumsum(weights,axis=1)
    disk=norm[:,lo-1]
    ann=norm[:,hi-1]-disk
    out=np.empty((n,len(images),len(lo),2))
    for j,value in enumerate(images):
        tot=np.cumsum(tally(area*value),axis=1)
        out[:,j,:,0]=tot[:,lo-1]/disk
        out[:,j,:,1]=(tot[:,hi-1]-tot[:,lo-1])/ann
    if not np.isfinite(out).all():
        raise ArithmeticError('nonfinite aperture')
    return out


def sample(ra,dec,masks,maps):
    i,x,y,edge,area=layout(ra,dec)
    safe,clean=im.masks_at(masks,x,y)
    if not (safe&clean).all():
        raise ValueError('masked science pixel')
    values=[z[y,x].astype(float)*scale for z,scale in zip(maps,im.SCALES,strict=True)]
    return measure(len(ra),i,edge,area,values)


def build(q):
    o.pr.check_inputs(im.x.FILES+MAPS)
    order=np.argsort(q.dec.values,kind='stable')
    result=np.empty((len(order),len(MAPS),len(RADII),2))
    with ExitStack() as stack:
        masks,maps=im.images(stack)
        for start in range(0,len(order),2048):
            i=order[start:start+2048]
            result[i]=sample(q.ra.values[i],q.dec.values[i],masks,maps)
            if start%(128*2048)==0:
                print('apertures',start+len(i),len(order),flush=True)
    return dict(means=result)


def collect(q,read_only=True):
    key=signature(*[Path(x.__file__) for x in (a,u,o,im,im.x)],Path(__file__),
                  o.pr.DATA/'checksums.json',o.pr.DATA/'sources.json',
                  q.id.values,q[['ra','dec']].values)
    if read_only and not PATH.exists():
        raise ValueError('run radio_aperture_data first')
    z=o.pr.cached(PATH,key,lambda:build(q))['means']
    if z.shape!=(len(q),len(MAPS),len(RADII),2) or not np.isfinite(z).all():
        raise ValueError('aperture cache')
    return z


def run():
    q,s=selected()
    values=collect(q,False)
    rows=[]
    for i,name in enumerate(MAPS):
        for j,r in enumerate(RADII):
            x,y=values[:,i,j].T
            rows.append(dict(map=name,radius=r,galaxies=len(q),disk=x.mean(),annulus=y.mean(),
                      contrast=(x-y).mean(),rms=np.sqrt(np.mean((x-y)**2)),
                      p01=np.quantile(x-y,.01),p99=np.quantile(x-y,.99)))
    print('pixels bytes',PATH.stat().st_size,flush=True)
    write('pixels',rows)


if __name__=='__main__':
    run()
