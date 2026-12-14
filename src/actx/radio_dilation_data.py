"""Z73. Mask controls before either source-related cut, including rejected positions."""
from pathlib import Path
from contextlib import ExitStack
from astropy.coordinates import SkyCoord
from astropy import units as u
import numpy as np
import pandas as pd
from . import radio_scatter_sample as r,radio_direct_audit as audit
from .compact import signature,write_csv

b,m,rs=r.b,r.m,r.rs
o,pr=m.o,m.pr
BASE=b.BASE.parent/'dilation'
DISTANCES=[12.,24.]


def write(key,rows):
    write_csv(o.ROOT/'results'/('radio_dilation_'+key+'.csv'),pd.DataFrame(rows))


def path(area):
    return BASE/(m.h.RADIO[area]+'.npz')


def directions(ra,dec):
    angles=np.arange(4)*np.pi/2.
    return o.geo.destination(ra[:,None,None],dec[:,None,None],
                             np.array(DISTANCES)[None,:,None],angles[None,None,:])


def indices(data):
    return np.flatnonzero((data['before']&2>0)&(data['all_flux']>=10.)&(data['all_flux']<500.))


def examine(area,ra,dec,flags,reused,valid):
    rng=np.random.default_rng(61498+m.u.AREAS.index(area))
    rows=np.unique(np.r_[rng.choice(len(ra),90,replace=False),
        np.argsort(abs(ra-180.))[:18],np.argsort(dec)[:18],np.argsort(-dec)[:18],
        np.flatnonzero(~reused)[:15],np.flatnonzero((valid<4).any(axis=1))[:15]])
    centers=SkyCoord(ra[rows],dec[rows],unit='deg')
    shifted=centers[:,None,None].directional_offset_by(np.array([270.,0.,90.,180.])*u.deg,
                              np.array(DISTANCES)[None,:,None]*u.arcmin)
    native=SkyCoord(*directions(ra[rows],dec[rows]),unit='deg')
    err=native.separation(shifted).arcsec.max()
    if err>1.e-7:
        raise ArithmeticError('displacement')
    with ExitStack() as stack:
        _,images=m.d.im.x.load(stack)
        expected=audit.flags(area,shifted.ravel(),images)
    np.testing.assert_equal(flags[rows],expected.reshape(shifted.shape))
    return np.r_[len(rows),shifted.size,err,(~reused[rows]).sum()]


def measure_new(area,ra,dec):
    """Z65 batches are formatted in sets of five. Discard any padding."""
    n=len(ra)
    if n==0 or ra.shape!=(n,) or dec.shape!=(n,):
        raise ValueError('new control locations')
    pad=(-n)%len(b.SLOTS)
    a,d=[np.pad(z,(0,pad),mode='edge') for z in (ra,dec)]
    return b.clearance(area,a,d).ravel()[:n]


def build(area,data):
    tree,cat=m.h.catalog(area)
    idx=np.flatnonzero(b.geographic(area,cat['ra'],cat['dec']))
    np.testing.assert_equal(data['all_flux'],cat['flux'][idx])
    j=indices(data)
    center=data['before'][j]
    ii=idx[j]
    ra,dec=cat['ra'][ii],cat['dec'][ii]
    neighbor,cluster=b.separations(ii,cat,tree)
    del tree,cat
    reuse=b.clear(center)
    use=np.searchsorted(data['source'],ii[reuse])
    np.testing.assert_equal(data['source'][use],ii[reuse])
    np.testing.assert_allclose(data['neighbor'][use],neighbor[reuse],atol=1.e-8)
    np.testing.assert_allclose(data['cluster'][use],cluster[reuse],atol=1.e-8)
    old,previous=b.positions(ra[reuse],dec[reuse])
    x,y=directions(ra,dec)
    np.testing.assert_allclose(old[:,1:],x[reuse,0],atol=1.e-10)
    np.testing.assert_allclose(previous[:,1:],y[reuse,0],atol=1.e-10)
    fresh=np.ones_like(x,dtype=bool)
    fresh[reuse,0,:]=False
    flags=np.zeros_like(x,dtype=np.uint8)
    flags[reuse,0]=data['channel'][use,1:]
    flags[fresh]=measure_new(area,x[fresh],y[fresh])
    valid=(flags&2>0).sum(axis=2)
    check=examine(area,ra,dec,flags,reuse,valid)
    cells=np.stack([rs.sky_blocks(ra,dec,*scale) for scale in m.GRIDS])
    return dict(cells=cells.astype(np.int32),stable=((neighbor>3.)&(cluster>10.)).astype(np.uint8),
                flags=flags,check=check)


def verify(area,data,record):
    t=m.collect(area)
    j=indices(data)
    n=len(j)
    if (record['flags'].shape!=(n,len(DISTANCES),4) or
        record['stable'].shape!=(n,) or (record['stable']>1).any()):
        raise ValueError('control layout')
    flux=data['all_flux'][j]
    band=np.searchsorted(m.FLUX,flux,side='right')-1
    for k,cells in enumerate(record['cells']):
        own=cells*100+band*2+record['stable']
        classes,counts=np.unique(own,return_counts=True)
        expected=t['group'+str(k)]
        use=(m.FLUX[(expected%100)//2]>=10.)&(m.FLUX[(expected%100)//2]<500.)
        np.testing.assert_array_equal(classes,expected[use])
        np.testing.assert_array_equal(counts,t['exposure'+str(k)][use,0])
    status=data['before'][j]
    for h in range(3):
        if np.any(b.clear(record['flags'],h)&(record['flags']&2==0)):
            raise ValueError('missing coverage')
    np.testing.assert_equal(record['flags'][b.clear(status),0],
             data['channel'][(data['flux']>=10.)&(data['flux']<500.),1:])


def collect(area,read_only=True):
    if read_only and not path(area).exists():
        raise ValueError('run radio_dilation_data')
    data=b.collect(area)
    modules=(b,r,m,m.h,m.d,m.d.im.x,o,o.pc,o.vd,o.geo,b.p.rp,rs,audit,audit.p)
    key=signature(Path(__file__),*[Path(z.__file__) for z in modules],
             b.path(area),m.path(area),pr.DATA/'checksums.json',pr.DATA/'sources.json')
    q=pr.cached(path(area),key,lambda:build(area,data))
    verify(area,data,q)
    idx=indices(data)
    return dict(**q,center=data['before'][idx],flux=data['all_flux'][idx])


def run(rebuild=False):
    if rebuild or any(not path(area).exists() for area in m.u.AREAS):
        pr.check_inputs(m.u.b.LAYERS)
    rows=[]
    for area in m.u.AREAS:
        v=collect(area,rebuild)
        if rebuild:
            old={k:q for k,q in v.items() if k not in ['flux','center']}
            audit.equal('dilation',area,old,build(area,b.collect(area)))
        t=v['check']
        for j,radius in enumerate(DISTANCES):
            current=v['flags'][:,j]
            n=(current&2>0).sum(axis=1)
            reused=b.clear(v['center']).sum()*4 if j==0 else 0
            rows.append(dict(area=area,radius=radius,F=len(n),reused=reused,
                 measured=current.size-reused,valid=n.sum(),paired=(n>=2).sum(),four=(n==4).sum(),
                 checked=t[1]/2,error_arcsec=t[2],failed_centers_checked=t[3],
                 bytes=path(area).stat().st_size))
    if not rebuild:
        write('audit',rows)
    print(pd.DataFrame(rows).to_string(index=False),flush=True)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in [[],['--rebuild']]:
        raise SystemExit('optional --rebuild only')
    run(bool(sys.argv[1:]))
