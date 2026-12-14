"""Z66. Native ACT shell means and native-beam contrasts at paired radio positions."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
import pandas as pd
from . import radio_direct as a
from .compact import signature,write_csv

b,d,rs=a.b,a.d,a.rs
im,o=d.im,b.o
ROOT=b.BASE.parent/'shell'
NARROW=11
SMALL,MAIN=d.RADII[:2]
RANGES=[(.5*k,.5*k+.5) for k in range(NARROW)]+[
        (0.,SMALL),(SMALL,SMALL*np.sqrt(2.)),(SMALL,MAIN),
        (0.,MAIN),(MAIN,MAIN*np.sqrt(2.)),(4.,5.5)]
LABELS=[f'r{k:02d}' for k in range(NARROW)]+['core','side','middle','disk','ring','outer']
WIDTHS=[1.2,1.6,2.,2.4,3.]
LIMITS=np.unique(RANGES)
EDGES=LIMITS[1:]
LO,HI=np.searchsorted(LIMITS,RANGES).T


def write(key,rows):
    write_csv(o.ROOT/'results'/('radio_shell_'+key+'.csv'),pd.DataFrame(rows))


def layout(ra,dec):
    """Spherical distance and pixel area at arbitrary CAR subpixel phases."""
    if np.any((dec<-63.)|(dec>=23.)) or not np.isfinite(ra+dec).all():
        raise ValueError('position')
    x=((21600.-120.*ra)%im.NX)[:,None]
    y=(7559.5+120.*dec)[:,None]
    r=EDGES[-1]*im.ARCMIN
    cosmin=np.cos(np.deg2rad(abs(dec).max())+r)
    width=int(np.ceil(.5+2.*np.arcsin(np.sin(r/2.)/cosmin)/im.STEP))
    h=int(np.ceil(.5+r/im.STEP))
    col=np.rint(x).astype(int)+np.arange(-width,width+1)
    row=np.rint(y).astype(int)+np.arange(-h,h+1)
    cos=np.cos(im.STEP*(row-7559.5))
    hav=np.sin(.5*im.STEP*(row-y))[:,:,None]**2
    coeff=cos*np.cos(np.deg2rad(dec))[:,None]
    hav=hav+coeff[:,:,None]*(np.sin(.5*im.STEP*(col-x))[:,None,:]**2)
    lim=np.sin(.5*im.ARCMIN*EDGES)**2
    i,j,k=np.nonzero(hav<=lim[-1])
    x,y=col[i,k]%im.NX,row[i,j]
    if (y<0).any() or (y>=im.NY-1).any():
        raise ValueError('edge')
    q=hav[i,j,k]
    return i,x,y,cos[i,j],np.searchsorted(lim,q),q


def weights(n,i,edge,area):
    """Area averages of arbitrary possibly intersecting intervals."""
    code=i*len(EDGES)+edge
    def sums(x):
        total=np.zeros((n,len(LIMITS)))
        total[:,1:]=np.cumsum(np.bincount(code,x,minlength=n*len(EDGES)).reshape(n,-1),axis=1)
        return total[:,HI]-total[:,LO]
    norm=sums(area)
    if np.any(norm<=0.):
        raise ArithmeticError('empty interval')
    return lambda v:sums(area*v)/norm


def cap(t):
    return np.stack([t[...,11]-t[...,12],t[...,14]-t[...,15]],axis=-1)


def gaussian(i,edge,area,q,center):
    """Response for a centered unit Gaussian at the targets only."""
    use=center[i]
    if not center.any():
        return np.empty((0,len(WIDTHS)))
    ids=np.cumsum(center)-1
    mean=weights(center.sum(),ids[i[use]],edge[use],area[use])
    arg=-4.*np.log(2.)*(2.*np.arcsin(np.sqrt(q[use]))/im.ARCMIN)**2
    out=[]
    for width in WIDTHS:
        x=cap(mean(np.exp(arg/width**2)))
        if (x<=0.).any():
            raise ValueError('positive beam response required')
        out.append(x[:,0]/x[:,1])
    return np.stack(out,axis=1)


def measure(ra,dec,masks,maps,center):
    i,x,y,area,edge,q=layout(ra,dec)
    ok,clean=im.masks_at(masks,x,y)
    if not (ok&clean).all():
        raise ArithmeticError('mask')
    avg=weights(len(ra),i,edge,area)
    val=np.stack([avg(img[y,x].astype(float)*s) for img,s in zip(maps,im.SCALES,strict=True)],axis=1)
    if not np.isfinite(val).all():
        raise ArithmeticError('map')
    return val,gaussian(i,edge,area,q,center)


def extract(name,data,idx,valid):
    ra,dec=b.positions(data['ra'][idx],data['dec'][idx])
    targets,slot=np.nonzero(np.column_stack([np.ones(len(idx),bool),valid]))
    order=np.argsort(dec[targets,slot],kind='stable')
    n=valid.sum(axis=1)
    values=np.zeros((len(idx),2,4,len(RANGES)))
    ratio=np.zeros((len(idx),len(WIDTHS)))
    error=np.zeros((4,2))
    with ExitStack() as stack:
        masks,maps=im.images(stack)
        for pos in range(0,len(order),1024):
            k=order[pos:pos+1024]
            ids,way=targets[k],slot[k]
            xy=ids,way
            on=way==0
            y,beam=measure(ra[xy],dec[xy],masks,maps,on)
            delta=abs(cap(y)-data['field'][idx[ids],way,:,:2])
            error=np.maximum(error,delta.max(axis=0))
            values[ids[on],0]=y[on]
            ratio[ids[on]]=beam
            np.add.at(values[:,1],ids[~on],y[~on])
            if pos%(256*1024)==0:
                print(name,pos+len(k),len(order),flush=True)
    values[:,1]/=n[:,None,None]
    if (error>data['rounding'][:,:2]+1.e-8).any() or (ratio<=0.).any():
        raise ArithmeticError('direct check')
    return values,ratio,error


def reduce(data,idx,values,ratio):
    cell=rs.sky_blocks(data['ra'][idx],data['dec'][idx])
    flux=data['flux'][idx]
    band=np.searchsorted(b.BANDS,flux,side='right')-1
    stable=(data['neighbor'][idx]>3.)&(data['cluster'][idx]>10.)&(flux<500.)
    code=cell*32+band*2+stable
    codes,n,v=rs.counts(code,values)
    z=cap(values[:,0]-values[:,1])
    res=z[:,:,0,None]-ratio[:,None,:]*z[:,:,1,None]
    beam=rs.counts(code,ratio)[2]
    return dict(cell=codes//32,band=codes%32//2,stable=codes%2,n=n,values=v,
                beam=beam,residual=rs.counts(code,res)[2])


def build(name,data):
    o.pr.check_inputs(b.b.b.LAYERS+d.MAPS)
    keep,valid=a.selection(data,1)
    idx=np.flatnonzero(keep)
    v,ratio,err=extract(name,data,idx,valid[keep])
    return dict(**reduce(data,idx,v,ratio),error=err,slots=np.array(len(idx)+valid[keep].sum()))


def path(name):
    return ROOT/(b.h.RADIO[name]+'.npz')


def collect(name,read_only=True):
    data=b.collect(name)
    key=signature(Path(__file__),*[Path(x.__file__) for x in (a,b,d,im,im.x,rs)],
                    name,o.pr.DATA/'checksums.json',o.pr.DATA/'sources.json',*data.values())
    if read_only and not path(name).exists():
        raise ValueError('run radio_shell_data')
    t=o.pr.cached(path(name),key,lambda:build(name,data))
    if (not np.isfinite(t['values']).all() or t['n'].sum()!=a.selection(data,1)[0].sum()
        or np.any(t['n']<=0.) or t['values'].shape!=(len(t['cell']),2,4,len(RANGES))
        or np.any(t['beam']<=0.)):
        raise ValueError('shell summary')
    return t


def run():
    rows=[]
    for name in b.b.AREAS:
        t=collect(name,False)
        print(name,path(name).stat().st_size,t['n'].sum(),flush=True)
        for j,label in enumerate(d.MAPS):
            for i,r in enumerate(d.RADII[:2]):
                rows.append(dict(area=name,n=t['n'].sum(),slots=t['slots'].item(),cells=len(t['n']),
                                 map=label,radius=r,error=t['error'][j,i]))
    write('precision',rows)


if __name__=='__main__':
    run()
