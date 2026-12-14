"""Z52. Observed and counterfactual signed slopes at all four B displacements."""
from pathlib import Path
from contextlib import ExitStack
import numpy as np
from astropy.io import fits
from . import microwave_shift as a
from .compact import signature

m=a.m
BASE=m.BASE/'uniform'
# Per summary keep level, signed west, signed north and perpendicular.
COLS=['level','west','north','cross']


def signed(z,u,v):
    f,x,y=np.moveaxis(z,-1,0)
    return np.stack([f,x*u,y*v,.5*(y*u-x*v)],axis=-1)


def control(p,images,n):
    """Evaluate all four sign choices. Negative west is reused by reversing the trial grid."""
    if not np.array_equal(a.SHIFTS,-a.SHIFTS[::-1]):
        raise ValueError('not reflection symmetric')
    result=0.
    for sign in [-1.,1.]:
        k=np.ones(n)
        g=a.measure(p,k,k*sign,images)
        result+=.25*(signed(g,1.,sign)+signed(g[:,:,::-1],-1.,-sign))
    np.testing.assert_allclose(result[:,:,::-1,...,0],result[...,0],atol=1.e-12)
    np.testing.assert_allclose(result[:,:,::-1,...,1:],-result[...,1:],atol=1.e-12)
    return result


def reference(t,flag):
    """Group controls by geographic cell, 1,1 versus other A, and radio label."""
    x=t.x.values.astype(int)%3==1
    y=t.y.values.astype(int)%3==1
    if not np.all(x|y):
        raise ValueError('A controls only')
    sky=a.s.rs.sky_blocks(t.ra.values,t.dec.values)
    return np.unique(np.column_stack([sky,1+(x&y).astype(int),flag]),axis=0,
                     return_inverse=True,return_counts=True)


def create(t,flag,images):
    code,j,n=reference(t,flag)
    total=np.zeros((len(n),len(a.RADII),len(a.SHIFTS),len(images),len(COLS)))
    col=t.x.values.astype(int)
    row=t.y.values.astype(int)
    order=np.argsort(row,kind='stable')
    for i in range(0,len(order),320):
        idx=order[i:i+320]
        p=a.box(col[idx],row[idx])
        if p['v'].min()<0 or p['v'].max()>=m.NY:
            raise ValueError('declination')
        data=[im[p['v'],p['u']].astype(float)*scale for im,scale in zip(images,m.SCALES,strict=True)]
        z=control(p,data,len(idx))
        np.add.at(total,j[idx],z)
    return dict(group=code,n=n,total=total)


def collect(tag,read_only=True):
    t,flag=a.sample(tag)
    use=(t.x.values%3==1)|(t.y.values%3==1)
    t,flag=t.loc[use].reset_index(drop=True),flag[use]
    group,j,n=reference(t,flag)
    key=signature(Path(__file__),Path(a.__file__),m.pr.DATA/'checksums.json',
                   m.pr.DATA/'sources.json',tag,t[['component','x','y']].values,flag,
                   group,j,m.MAPS,a.SHIFTS,a.RADII)
    path=BASE/(tag+'.npz')
    if read_only and not path.exists():
        raise ValueError('run microwave_uniform first')
    def builder():
        m.pr.check_inputs(m.MAPS)
        with ExitStack() as stack:
            images=[]
            for name in m.MAPS:
                h=stack.enter_context(fits.open(m.x.raw(name),memmap=True))[0]
                m.grid(h.header,name)
                images.append(h.data)
            return create(t,flag,images)
    d=m.pr.cached(path,key,builder)
    np.testing.assert_equal(group,d['group'])
    np.testing.assert_equal(n,d['n'])
    z=d['total']
    assert np.isfinite(z).all() and z.shape==(len(n),3,21,4,4)
    np.testing.assert_allclose(z[:,:,10,:,1:],0.,atol=1.e-12)
    if not read_only:
        print(tag,len(t),len(n),path.stat().st_size,flush=True)
    return d


def blocks(tag):
    """Collapse on region, class (B, other A or 1,1), observed radio flag."""
    v=a.collect(tag)
    d=collect(tag)
    sky,x,y,hit=v['group'].T
    b=(x!=1)&(y!=1)
    code,j=np.unique(sky,return_inverse=True)
    counts=np.zeros((len(code),3,2),int)
    sums=np.zeros(counts.shape+(len(a.RADII),len(a.SHIFTS),4,4))
    np.add.at(counts,(j[b],0,hit[b]),v['n'][b])
    xb=a.offsets(x[b])[:,None,None,None]
    yb=a.offsets(y[b])[:,None,None,None]
    np.add.at(sums,(j[b],0,hit[b]),signed(v['total'][b],xb,yb))
    cells,group,status=d['group'].T
    loc=np.searchsorted(code,cells)
    np.testing.assert_array_equal(code[loc],cells)
    np.add.at(counts,(loc,group,status),d['n'])
    np.add.at(sums,(loc,group,status),d['total'])
    # At zero trial displacement the mean level is independent of the sign choice.
    n=np.zeros_like(counts)
    levels=np.zeros_like(sums[:,:,:,:,10,:,0])
    idx=(j,np.where(b,0,1+((x==1)&(y==1)).astype(int)),hit)
    np.add.at(n,idx,v['n'])
    np.add.at(levels,idx,v['total'][:,:,10,:,0])
    np.testing.assert_array_equal(n,counts)
    np.testing.assert_allclose(levels,sums[:,:,:,:,10,:,0],atol=1.e-8,rtol=1.e-11)
    return code,counts,sums


if __name__=='__main__':
    for key in a.q.r.rp.TAGS:
        collect(key,False)
        blocks(key)
