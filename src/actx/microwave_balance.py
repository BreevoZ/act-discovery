"""Z52b. Common-direction reference gradients and signed local contrasts."""
from pathlib import Path
from contextlib import ExitStack
import numpy as np
from astropy.io import fits
from . import microwave_uniform as u
from .compact import signature

a,m=u.a,u.m
BASE=m.BASE/'even'


def balanced_control(points,images,n):
    """Keep mean vector as well as its per-axis signed sum over four choices."""
    even=0.
    odd=0.
    for sign in [-1.,1.]:
        k=np.ones(n)
        g=a.measure(points,k,k*sign,images)
        rev=g[:,:,::-1]
        even+=.25*(g[...,1:]+rev[...,1:])
        odd+=.25*(u.signed(g,1.,sign)+u.signed(rev,-1.,-sign))
    return even,odd


def make(t,flag,d):
    group,j,n=u.reference(t,flag)
    np.testing.assert_equal(d['group'],group)
    np.testing.assert_equal(d['n'],n)
    z=np.zeros(d['total'].shape[:-1]+(2,))
    odd=np.zeros_like(d['total'])
    m.pr.check_inputs(m.MAPS)
    with ExitStack() as stack:
        maps=[]
        for name in m.MAPS:
            file=stack.enter_context(fits.open(m.x.raw(name),memmap=True))[0]
            m.grid(file.header,name)
            maps.append(file.data)
        col=t.x.values.astype(int)
        row=t.y.values.astype(int)
        order=np.argsort(row,kind='stable')
        for i in range(0,len(order),320):
            k=order[i:i+320]
            pt=a.box(col[k],row[k])
            if pt['v'].min()<0 or pt['v'].max()>=m.NY:
                raise ValueError('uncovered fields')
            images=[img[pt['v'],pt['u']].astype(float)*scale for img,scale in zip(maps,m.SCALES,strict=True)]
            f,g=balanced_control(pt,images,len(k))
            np.add.at(z,j[k],f)
            np.add.at(odd,j[k],g)
    np.testing.assert_allclose(odd,d['total'],atol=1.e-10,rtol=0.)
    if not np.isfinite(z).all():
        raise ArithmeticError('finite reference')
    return dict(positive=z[:,:,10:])


def collect(tag,read_only=True):
    t,flag=a.sample(tag)
    use=(t.x.values%3==1)|(t.y.values%3==1)
    t,flag=t.loc[use].reset_index(drop=True),flag[use]
    d=u.collect(tag)
    dest=BASE/(tag+'.npz')
    if read_only and not dest.exists():
        raise ValueError('run microwave_balance first')
    stamp=signature(Path(__file__),Path(u.__file__),Path(a.__file__),m.pr.DATA/'checksums.json',
            d['group'],d['n'],d['total'],t[['component','x','y']].values,flag)
    p=m.pr.cached(dest,stamp,lambda:make(t,flag,d))['positive']
    even=np.concatenate([p[:,:,:0:-1],p],axis=2)
    if not read_only:
        print(tag,len(t),dest.stat().st_size,flush=True)
    return d,even


def counts(tag):
    """Cell by radio label by sign class by axis, with slopes as trailing array."""
    d,even=collect(tag)
    old=a.collect(tag)
    sky,x,y,hit=old['group'].T
    code,j=np.unique(sky,return_inverse=True)
    b=(x!=1)&(y!=1)
    weight=np.zeros((len(code),2,4,2))
    total=np.zeros(weight.shape+(len(a.RADII),len(a.SHIFTS),len(m.MAPS)))
    base=np.zeros_like(total)
    regions,label,radio=d['group'].T
    loc=np.searchsorted(code,regions)
    np.testing.assert_array_equal(code[loc],regions)
    for k,signs in enumerate([x,y]):
        slot=(j[b],hit[b],signs[b]//2,k)
        np.add.at(weight,slot,old['n'][b])
        np.add.at(total,slot,old['total'][b,...,1+k])
        for sel,sgn in enumerate([1.,-1.]):
            slot=(loc,radio,label+1,k)
            # Select the within-axis sign while averaging both signs of the other axis.
            both=even[...,k]+sgn*d['total'][...,1+k]
            if sel==0:
                np.add.at(weight,slot,d['n'])
            dest=total if sel==0 else base
            np.add.at(dest,slot,both)
    # Retain the alternative reference gradient for minus; the B part is unchanged.
    assert np.array_equal(weight[:,:,:2].sum(axis=2)[:,:,0],weight[:,:,:2].sum(axis=2)[:,:,1])
    return code,weight,total,base[:,:,2:].copy()


if __name__=='__main__':
    for key in a.q.r.rp.TAGS:
        collect(key,False)
        counts(key)
