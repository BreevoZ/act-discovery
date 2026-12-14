"""Z63. Native ACT apertures and radio multiplicity including high southern latitudes."""
import numpy as np
from scipy.spatial import cKDTree
from . import radio_uniform_data as b

d,o,p=b.d,b.o,b.g.p
im=d.im
RADIO={'south':'sumss','north':'nvss'}


def layout(ra,dec):
    """Outer cap bounds from the haversine formula, then exact pixel distances."""
    if np.any((dec<-63.)|(dec>=23.)) or not np.isfinite(ra+dec).all():
        raise ValueError('declination')
    x=((21600.-120.*ra)%im.NX)[:,None]
    y=(7559.5+120.*dec)[:,None]
    radius=d.EDGE[-1]*im.ARCMIN
    min_cos=np.cos(np.deg2rad(abs(dec).max())+radius)
    half=int(np.ceil(.5+2.*np.arcsin(np.sin(radius/2.)/min_cos)/im.STEP))
    height=int(np.ceil(.5+radius/im.STEP))
    col=np.rint(x).astype(int)+np.arange(-half,half+1)
    row=np.rint(y).astype(int)+np.arange(-height,height+1)
    lon=np.sin(.5*im.STEP*(col-x))**2
    lat=np.sin(.5*im.STEP*(row-y))**2
    pixel_cos=np.cos(im.STEP*(row-7559.5))
    term=np.cos(np.deg2rad(dec))[:,None]*pixel_cos
    hav=lat[:,:,None]+term[:,:,None]*lon[:,None,:]
    lim=np.sin(.5*d.EDGE*im.ARCMIN)**2
    i,r,c=np.nonzero(hav<=lim[-1])
    edge=np.searchsorted(lim,hav[i,r,c])
    a=col[i,c]%im.NX
    v=row[i,r]
    if (v<0).any() or (v>=im.NY-1).any():
        raise ValueError('map truncation')
    return i,a,v,edge,pixel_cos[i,r]


def sample(ra,dec,masks,maps):
    i,x,y,edge,area=layout(ra,dec)
    safe,clean=im.masks_at(masks,x,y)
    if not np.all(safe&clean):
        raise ValueError('masked pixel')
    values=[z[y,x].astype(float)*scale for z,scale in zip(maps,im.SCALES,strict=True)]
    return d.measure(len(ra),i,edge,area,values)


def catalog(name):
    tag=RADIO[name]
    p.rp.files.validate(p.rp.files.path(tag),tag)
    cat=p.rp.catalog(tag)
    if not np.isfinite(cat['flux']).all():
        raise ValueError('invalid flux')
    tree=cKDTree(o.rb.xyz(cat['ra'],cat['dec']))
    return tree,cat


def hits(ra,dec,source):
    tree,cat=source
    n=len(ra)
    shape=(n,len(d.EDGE))
    count=np.zeros(shape,np.uint16)
    peak=np.zeros(shape,float)
    for start in range(0,n,16384):
        k=slice(start,start+16384)
        i,j,r=p.candidates(ra[k],dec[k],tree,cat)
        idx=np.searchsorted(d.EDGE,r)
        loc=i+start,idx
        np.add.at(count,loc,1)
        np.maximum.at(peak,loc,cat['flux'][j])
    return count,peak


def regions(y,j,maximum=False):
    lo,hi=d.bins()
    agg=np.max if maximum else np.sum
    disk=agg(y[:,:lo[j]],axis=1)
    ring=agg(y[:,lo[j]:hi[j]],axis=1)
    union=np.maximum(disk,ring) if maximum else disk+ring
    return np.column_stack([disk,ring,union])
