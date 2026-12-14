"""Z61. Bit-packed membership of DESI randoms in the clear ACT footprint."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.coordinates import SkyCoord
from . import radio_aperture_data as d
from .compact import signature,write_csv

o,pr=d.o,d.o.pr
BASE=d.BASE/'random'
CAPS=pr.RANDOMS
LAYERS=d.im.x.FILES
RADIUS=[16.,3.7,3.7]
SIZES=[9389588,4959721]
PARTS=['raw','optical','dec','galactic','footprint','S','I']
SEED=938361


def write(key,rows):
    write_csv(o.ROOT/'results'/('radio_random_'+key+'.csv'),pd.DataFrame(rows))


def optical(ra,dec,z,w):
    valid=(z>=.45)&(z<1.05)&(w>0.)
    i=np.flatnonzero(valid&(dec>=-34.5)&(dec<23.))
    b=SkyCoord(ra[i],dec[i],unit='deg').galactic.b.deg
    use=i[abs(b)>20.]
    return use,np.array([len(ra),valid.sum(),len(i),len(use)])


def process(t):
    n=len(t)
    ra=t['RA'].astype(float)
    dec=t['DEC'].astype(float)
    if not np.isfinite(ra+dec).all() or (ra<0.).any() or (ra>=360.).any():
        raise ValueError('invalid coordinates')
    valid=[]
    flow=np.zeros(4,dtype=int)
    for k in range(0,n,250000):
        sub=slice(k,k+250000)
        idx,count=optical(ra[sub],dec[sub],t['Z'][sub].astype(float),t['WEIGHT'][sub].astype(float))
        valid.append(k+idx)
        flow+=count
    j=np.concatenate(valid)
    j=j[np.argsort(dec[j],kind='stable')]
    kept=list(flow)
    print('optical',flow,flush=True)
    for name,r in zip(LAYERS,RADIUS,strict=True):
        hdr,prefix=o.vd.grid(name)
        ok=o.pc.caps(prefix,hdr,ra[j],dec[j],r)
        j=j[ok]
        del prefix
        kept.append(len(j))
        print(name,len(j),flush=True)
    mask=np.zeros(n,bool)
    mask[j]=True
    return dict(flow=np.array(kept),bits=np.packbits(mask))


def path(name):
    if name not in CAPS:
        raise KeyError(name)
    return BASE/(name+'_bits.npz')


def stamp(name):
    return signature(name,*map(Path,[__file__,d.__file__,o.__file__,o.vd.__file__,
          o.cap_mask.__file__,o.pc.__file__,o.geo.__file__,d.im.x.__file__]),
          pr.DATA/'checksums.json',pr.DATA/'sources.json')


def collect(name,read_only=True):
    source=path(name)
    if read_only and not source.exists():
        raise ValueError('run radio_random_data')
    def generate():
        with fits.open(o.raw(name),memmap=True) as h:
            return process(h[1].data)
    x=pr.cached(source,stamp(name),generate)
    n=SIZES[CAPS.index(name)]
    keep=np.unpackbits(x['bits'],count=n).astype(bool)
    if x['flow'][0]!=n or (np.diff(x['flow'])>0).any() or keep.sum()!=x['flow'][-1]:
        raise ValueError('selection count')
    return keep,x['flow']


def halves(name):
    k=CAPS.index(name)
    return np.random.default_rng(SEED+k).integers(2,size=SIZES[k],dtype=np.int8)


def run():
    pr.check_inputs(CAPS+LAYERS)
    if LAYERS!=['mask4','sources4','inpaint4']:
        raise ValueError('order')
    out=[]
    for name in CAPS:
        use,flow=collect(name,False)
        print(name,flow,path(name).stat().st_size,flush=True)
        out.append(dict(cap=name,**dict(zip(PARTS,flow,strict=True)),second=halves(name)[use].sum()))
    write('flow',out)


if __name__=='__main__':
    run()
