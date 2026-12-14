"""Z55. Label-invariant corner images, controls and an interior-sample audit."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
from . import microwave_corner_check as q
from .compact import signature

p=q.p
a,m,rs=p.a,p.m,p.rs
BASE=m.BASE/'labels'
CLASSES=np.array([[1,1],[1,-1],[-1,1],[-1,-1]])
OFF=np.array([[0,0],[60,0],[-60,0],[0,60],[0,-60]])
SCALES=np.array([2.,20.,2.,2.])


def corner(u,v):
    return p.anchor(u)%m.NX,p.anchor(v)


def locations(x,y):
    if (x%3).any() or (y%3).any():
        raise ValueError('not a grid corner')
    ra,dec=m.x.coordinates(y,x)
    o=np.column_stack(q.o.lc.orient(ra,dec))
    return ra,dec,o,rs.sky_blocks(ra,dec)


def labels(u,v,orient):
    s=np.column_stack([a.offsets(u),a.offsets(v)])
    if not np.all(abs(s)==1):
        raise ValueError('not four-way B')
    k=(2*(s[:,0]!=orient[:,0])+(s[:,1]!=orient[:,1])).astype(int)
    np.testing.assert_equal(CLASSES[k],s*orient)
    return k


def support(x,y,masks,width,own=None):
    """All relevant mask pixels within the 5 arcmin corner cap."""
    dy,dx=np.mgrid[-9:10,-24:25]
    f,s,i=masks
    inside=np.ones(len(x),bool)
    clean=np.ones(len(x),bool)
    if width.max()>=24:
        raise ValueError('truncated mask audit')
    for k in range(0,len(x),420):
        pick=np.arange(k,min(k+420,len(x)))
        z=y[pick]
        row=z[:,None]+dy.ravel()
        col=(x[pick,None]+dx.ravel())%m.NX
        inmap=(row>=0)&(row<m.NY)
        keep=abs(dx.ravel())<=width[z][:,dy.ravel()+9]
        idx=row.clip(0,m.NY-1),col
        good=inmap&(f[idx]>.99)&(i[idx]==128)
        inside[pick]=np.all(~keep|good,axis=1)
        excluded=s[idx]!=128
        if own is not None:
            u,v,shape=own
            dist=(col-u[pick,None]+m.NX//2)%m.NX-m.NX//2
            gap=row-v[pick,None]
            self=(abs(gap)<=5)&(abs(dist)<=shape[v[pick,None],gap.clip(-5,5)+5])
            if np.any(self&~excluded):
                raise ArithmeticError('target disk not fully represented')
            excluded&=~self
        clean[pick]=np.all(~keep|~excluded,axis=1)
    return inside,clean


def measure(x,y,images):
    """Only the integer corner and the four image arrays enter this function."""
    if not np.all((x%3==0)&(y%3==0)):
        raise ValueError('unaligned corner')
    dy,dx=np.mgrid[-7:7,-14:15]
    out=np.zeros((len(x),4,2))
    order=np.argsort(y,kind='stable')
    for k in range(0,len(x),600):
        ix=order[k:k+600]
        lat=(y[ix]-7560.)[:,None]*m.STEP
        row=y[ix,None]+dy.ravel()
        pixel=(row+.5-7560.)*m.STEP
        geom=a.distance(lat,pixel,dx.ravel()*m.STEP)
        keep=geom[0]<4.*np.sin(m.ARCMIN)**2
        if np.any(keep[:,(abs(dx.ravel())>=14)|(abs(dy.ravel()+.5)>=6.5)]):
            raise ValueError('corner support')
        j,l=np.nonzero(keep)
        idx=row[j,l],(x[ix[j]]+dx.ravel()[l])%m.NX
        if idx[0].min()<0 or idx[0].max()>=m.NY:
            raise ValueError('off map')
        _,west,north=a.kernel(j,np.cos(pixel[j,l]),2.,[v[j,l] for v in geom])
        for b,(image,scale) in enumerate(zip(images,m.SCALES,strict=True)):
            vals=scale*image[idx].astype(float)
            for h,co in enumerate([west,north]):
                out[ix,b,h]=np.bincount(j,co*vals)
    if not np.isfinite(out).all():
        raise ValueError('nonfinite slopes')
    return out


def input_table(tag):
    t,_,saved=p.collect(tag)
    _,d=q.survey(tag)
    u,v=t.x.values.astype(int),t.y.values.astype(int)
    x,y=corner(u,v)
    if len(np.unique(y*m.NX+x))!=len(t):
        raise ValueError('nonunique corner')
    ra,dec,o,cell=locations(x,y)
    np.testing.assert_allclose(saved['position'],np.column_stack([ra,dec]),atol=1.e-9,rtol=0.)
    return u,v,x,y,o,cell,d['corner'],saved['corner']


def create(tag,raw,grid,masks,images):
    u,v,x,y,o,_,_,check=raw
    ra,dec,_,_=locations(x,y)
    for dx in [-1,0]:
        for dy in [-1,0]:
            xx,yy=corner((x+dx)%m.NX,y+dy)
            np.testing.assert_equal(xx,x)
            np.testing.assert_equal(yy,y)
    lat=SkyCoord(ra,dec,unit='deg').galactic.b.deg
    sky=(abs(lat)>20.02)&(dec>=-34.48 if tag=='nvss' else dec< -35.52)
    width=m.x.g.disk(grid,10.)
    shape=m.x.g.disk(grid,6.*m.x.SCALE)
    inside,isolated=support(x,y,masks,width,(u,v,shape))
    point=measure(x,y,images)
    np.testing.assert_allclose(point,check,atol=1.e-5,rtol=0.)
    z=np.zeros((len(u),4,4,2))
    clean=np.zeros((len(u),4),bool)
    for k,(dx,dy) in enumerate(OFF[1:]):
        row=y+dy
        col=(x+dx)%m.NX
        sel=(row>=10)&(row<m.NY-10)
        good,ok=support(col[sel],row[sel],masks,width)
        clean[sel,k]=good&ok
        use=clean[:,k]
        z[use,k]=measure(col[use],row[use],images)
    return dict(image=point,blank=z,available=clean,inside=inside,isolated=isolated,sky=sky)


def build(tag,raw):
    m.pr.check_inputs(m.x.FILES+m.MAPS)
    with ExitStack() as stack:
        grid,masks=m.x.load(stack)
        maps=[]
        for key in m.MAPS:
            h=stack.enter_context(fits.open(m.x.raw(key),memmap=True))[0]
            m.grid(h.header,key)
            maps.append(h.data)
        return create(tag,raw,grid,masks,maps)


def collect(tag,read_only=True):
    raw=input_table(tag)
    stamp=signature(Path(__file__),Path(a.__file__),Path(p.__file__),Path(q.__file__),
                  Path(m.x.g.__file__),m.pr.DATA/'checksums.json',m.pr.DATA/'sources.json',tag,*raw)
    path=BASE/(tag+'.npz')
    if read_only and not path.exists():
        raise ValueError('run microwave_label_pixel first')
    d=m.pr.cached(path,stamp,lambda:build(tag,raw))
    if not read_only:
        print(tag,len(raw[0]),path.stat().st_size,flush=True)
    u,v,x,y,o,cell,hit,check=raw
    _,dec,_,_=locations(x,y)
    return dict(**d,label=labels(u,v,o),orient=o,cell=cell,hit=hit,
                cosine=np.cos(np.deg2rad(dec)),site=x+m.NX*y,
                strict=d['inside']&d['isolated']&d['sky'],residual=abs(d['image']-check).max(axis=(1,2)))


def run():
    rows=[]
    seen=set()
    for tag in q.rp.TAGS:
        d=collect(tag,False)
        if seen.intersection(d['site']):
            raise ArithmeticError('cross-area leakage')
        seen.update(d['site'])
        for flag in [False,True]:
            ok=d['hit']==flag
            second=d['available'].sum(axis=1)>=2
            complete=d['available'].all(axis=1)
            def count(mask):
                return (ok&mask).sum()
            h=np.bincount(d['label'][ok],minlength=4)
            rows.append(dict(tag=tag,status='hit' if flag else 'miss',sites=ok.sum(),
                 peak_error=d['residual'][ok].max(),footprint=count(d['inside']),
                 isolated=count(d['isolated']),sky=count(d['sky']),strict=count(d['strict']),
                 two=count(second),four=count(complete),both=count(second&d['strict']),
                 ff=h[0],fo=h[1],of=h[2],oo=h[3]))
            print(rows[-1],flush=True)
    a.h.write('label_pixel',rows)


if __name__=='__main__':
    run()
