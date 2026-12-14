"""Z60. Every NVSS component in disk and annulus including rotated controls."""
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from . import radio_aperture_data as d
from .compact import signature

o,u,rp=d.o,d.u,d.a.rp
PATH=d.BASE/'hits.npz'


def candidates(ra,dec,tree,cat):
    radius=2.*np.sin(d.EDGE[-1]*d.im.ARCMIN/2.)+1.e-12
    pairs=tree.query_ball_point(o.rb.xyz(ra,dec),radius,return_sorted=True,workers=3)
    i=np.repeat(np.arange(len(ra)),[len(x) for x in pairs])
    j=np.concatenate(pairs).astype(int)
    r=abs(o.geo.vector(ra[i],dec[i],cat['ra'][j],cat['dec'][j]))
    k=r<=d.EDGE[-1]
    return i[k],j[k],r[k]


def code(n,i,r,flux):
    """Summarize occupancy, multiplicity and peak integrated flux density per radial bin."""
    size=len(d.EDGE)
    h=size*i+np.searchsorted(d.EDGE,r)
    number=np.bincount(h,minlength=size*n).reshape(n,size)
    if (number>255).any():
        raise ArithmeticError('multiplicity')
    peak=np.zeros(n*size,np.float32)
    np.maximum.at(peak,h,flux)
    mask=((number>0)@(1<<np.arange(size))).astype(np.uint8)
    return mask,number.astype(np.uint8),peak.reshape(n,size)


def raw():
    rp.files.validate(rp.files.path('nvss'),'nvss')
    cat=rp.catalog('nvss')
    if not np.isfinite(cat['flux']).all() or np.any(cat['flux']<=0.):
        raise ValueError('nonpositive NVSS flux')
    return cat


def build(q,s,cat=None,trace=True):
    cat=raw() if cat is None else cat
    tree=cKDTree(o.rb.xyz(cat['ra'],cat['dec']))
    mask=np.empty((len(q),9),np.uint8)
    number=np.empty((len(q),len(d.EDGE)),np.uint8)
    peak=np.empty_like(number,dtype=np.float32)
    for slot in range(9):
        ra,dec=u.positions(q,slot)
        for a in range(0,len(q),16384):
            k=slice(a,a+16384)
            i,j,r=candidates(ra[k],dec[k],tree,cat)
            n=len(ra[k])
            nearest=np.full(n,65535.)
            b=r<=1.
            np.minimum.at(nearest,i[b],np.ceil(r[b]*60000.))
            np.testing.assert_equal(nearest,s['nvss'][k,slot])
            bits,num,val=code(n,i,r,cat['flux'][j])
            mask[k,slot]=bits
            if slot==0:
                number[k]=num
                peak[k]=val
        if trace:
            print('NVSS',slot,(mask[:,slot]>0).sum(),flush=True)
    flags=((number>0)@(1<<np.arange(len(d.EDGE)))).astype(np.uint8)
    np.testing.assert_equal(mask[:,0],flags)
    np.testing.assert_equal(peak>0,number>0)
    return dict(mask=mask,number=number,peak=peak)


def collect(q,s,read_only=True):
    key=signature(Path(__file__),Path(d.__file__),u.stamp(q,'nvss'),s['nvss'])
    if read_only and not PATH.exists():
        raise ValueError('run radio_aperture_hits first')
    return o.pr.cached(PATH,key,lambda:build(q,s))


def regions(j):
    lo,hi=d.bins()
    left=(1<<lo[j])-1
    both=(1<<hi[j])-1
    return left,both-left


def flags(data,j=d.MAIN,slot=0):
    z=data['mask'][:,slot].astype(int)
    x,y=regions(j)
    return (z&x)>0,(z&y)>0


def run():
    q,s=d.selected()
    data=collect(q,s,False)
    rows=[]
    for slot in range(9):
        for j,r in enumerate(d.RADII):
            x,y=flags(data,j,slot)
            rows.append(dict(position=slot,radius=r,fields=len(q),disk=x.sum(),
             annulus=y.sum(),both=(x&y).sum(),neither=(~(x|y)).sum()))
    d.write('hits',rows)
    print('hits bytes',PATH.stat().st_size,flush=True)


if __name__=='__main__':
    run()
