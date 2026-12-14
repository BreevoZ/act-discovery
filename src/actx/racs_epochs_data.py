"""Z85. Native ACT support and clearance for the two radio epochs."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
from . import racs_epochs_radio as b,radio_dilation_data as offsets
from . import exclusion_extract as e,companion_mask_audit as audit
from .compact import signature

o,pr=b.o,e.pr
PATH=b.r.BASE/'low2_support.npz'
RADIUS=[3.7,6.,10.]


def positions(v,i):
    ra,dec=v['ra'][i],v['dec'][i]
    x,y=offsets.directions(ra,dec)
    return np.column_stack([ra,x.reshape(-1,8)]),np.column_stack([dec,y.reshape(-1,8)])


def direct(coords,images):
    ra,dec=coords.ra.deg,coords.dec.deg
    val=b.domain(dec,coords.galactic.b.deg).astype('u1')
    for j,(name,image) in enumerate(zip(e.FILES,images,strict=True)):
        wcs=WCS(fits.getheader(o.raw(name)))
        idx=val>0 if j==0 else val&2>0
        sel=np.flatnonzero(idx)
        for k,r in enumerate([16.] if j==0 else RADIUS):
            bit=2 if j==0 else 1<<(2+3*(j-1)+k)
            for start in range(0,len(sel),40):
                ii=sel[start:start+40]
                bad=audit.direct(ra[ii],dec[ii],image,wcs,r,cover=j==0)[1]
                val[ii[~bad]]+=bit
    return val


def compare(ra,dec,flags):
    rng=np.random.default_rng(85503)
    i=np.unique(np.r_[rng.choice(len(ra),94,replace=False),np.argsort(abs(ra[:,0]-180.))[:16],
         np.argsort(abs(dec[:,0]+40.))[:12],np.flatnonzero((flags[:,0]&6)==2)[:12]])
    centers=SkyCoord(ra[i,0],dec[i,0],unit='deg')
    arr=centers[:,None,None].directional_offset_by(np.array([270.,0.,90.,180.])*u.deg,
                         np.array([12.,24.])[None,:,None]*u.arcmin)
    old=SkyCoord(ra[i,1:],dec[i,1:],unit='deg')
    error=arr.reshape(-1,8).separation(old).arcsec.max()
    if error>1.e-7:
        raise ArithmeticError('offset')
    with ExitStack() as stack:
        _,images=e.load(stack)
        expected=direct(SkyCoord(ra[i].ravel(),dec[i].ravel(),unit='deg'),images)
    np.testing.assert_array_equal(expected,flags[i].ravel())
    return len(i),error


def calculate(v,i):
    pr.check_inputs(e.FILES)
    ra,dec=positions(v,i)
    x,y=ra.ravel(),dec.ravel()
    lat=SkyCoord(x,y,unit='deg').galactic.b.deg
    f=b.domain(y,lat).astype('u1')
    j=np.flatnonzero(f)
    j=j[np.argsort(y[j],kind='stable')]
    hdr,table=o.vd.grid(e.FILES[0])
    j=j[o.pc.caps(table,hdr,x[j],y[j],16.)]
    del table
    f[j]+=2
    print(len(i),'matched anchors,',len(j),'eligible locations',flush=True)
    for l,name in enumerate(e.FILES[1:]):
        hdr,table=o.vd.grid(name)
        a=j
        for k,r in enumerate(RADIUS):
            a=a[o.pc.caps(table,hdr,x[a],y[a],r)]
            f[a]+=1<<(2+l*3+k)
        del table
    z=f.reshape(ra.shape)
    n,err=compare(ra,dec,z)
    return dict(index=i,first=v['id'][i],second=v['p_id'][i],flags=z,
                checked=np.array([n,9*n]),error=np.array([err]))


def version():
    src=[b,b.r,b.r2,b.r.a,b.d,offsets,e,audit,o,o.rb,o.geo,o.vd,o.pc]
    return signature(Path(__file__),*[Path(mod.__file__) for mod in src],
          pr.DATA/'checksums.json',pr.DATA/'sources.json',b.r.a.PINS,b.r2.PINS)


def collect(allow=False,rebuild=False):
    v=b.matched()
    i=np.flatnonzero(b.pool(v))
    if not allow and not PATH.exists():
        raise ValueError('run racs_epochs_data')
    z=pr.cached(PATH,version(),lambda:calculate(v,i))
    np.testing.assert_array_equal(z['index'],i)
    np.testing.assert_array_equal(z['first'],v['id'][i])
    np.testing.assert_array_equal(z['second'],v['p_id'][i])
    if rebuild:
        fresh=calculate(v,i)
        for key,w in fresh.items():
            np.testing.assert_array_equal(z[key],w)
        print('rebuild',signature(*fresh.values()),flush=True)
    return v,z


def run(rebuild=False):
    v,z=collect(True,rebuild)
    flags=z['flags']
    if flags.shape!=(len(z['index']),9) or (flags[:,0]&1==0).any():
        raise ArithmeticError('footprint flag layout')
    if rebuild:
        return
    rows=[]
    for l,col in enumerate(flags.T):
        t=dict(slot=l,n=len(col),geography=(col&1>0).sum(),footprint=(col&2>0).sum(),
               direct=z['checked'][0],geometry_error=z['error'][0])
        for k,key in enumerate(['S','S6','S10','I','I6','I10']):
            t[key]=(col&(4<<k)>0).sum()
        rows.append(t)
    b.write('locations',rows)
    print(rows[0],PATH.stat().st_size,flush=True)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in [[],['--rebuild']]:
        raise SystemExit('optional --rebuild only')
    run(bool(sys.argv[1:]))
