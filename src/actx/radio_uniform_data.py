"""Z63. Independent equal-solid-angle scrambles and ACT clearance cuts."""
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.stats import qmc
from . import radio_random_data as b,radio_aperture as g
from .compact import signature,write_csv

o,d,pr,rs=b.o,b.d,b.pr,g.rs
AREAS=['south','north']
BOUNDS=[(-63.,-35.5),(-34.5,23.)]
BASE=d.BASE/'uniform'
POWER=22
SEED=837104
PARTS=['total','galactic','footprint','S','I']


def write(key,rows):
    write_csv(o.ROOT/'results'/('radio_uniform_'+key+'.csv'),pd.DataFrame(rows))


def points(name,half,power=POWER):
    """Uniform in right ascension and sine of declination, with reproducible scrambling."""
    k=AREAS.index(name)
    if half not in [0,1]:
        raise ValueError('unknown half')
    low,high=np.sin(np.deg2rad(BOUNDS[k]))
    v=qmc.Sobol(2,scramble=True,seed=SEED+2*k+half).random_base2(power)
    return v[:,0]*360.,np.rad2deg(np.arcsin(low+v[:,1]*(high-low)))


def selection(name,half):
    ra,dec=points(name,half)
    n=len(ra)
    keep=np.empty(n,bool)
    for pos in range(0,n,200000):
        i=slice(pos,pos+200000)
        coord=o.SkyCoord(ra[i],dec[i],unit='deg')
        keep[i]=abs(coord.galactic.b.deg)>20.
    j=np.flatnonzero(keep)
    j=j[np.argsort(dec[j],kind='stable')]
    flow=[n,len(j)]
    for key,radius in zip(b.LAYERS,b.RADIUS,strict=True):
        hdr,prefix=o.vd.grid(key)
        ok=o.pc.caps(prefix,hdr,ra[j],dec[j],radius)
        del prefix
        j=j[ok]
        flow.append(len(j))
        print(name,half,key,len(j),flush=True)
    keep[:]=False
    keep[j]=True
    return dict(flow=np.array(flow),bits=np.packbits(keep),coordinates=signature(ra,dec))


def path(name,half):
    if name not in AREAS or half not in [0,1]:
        raise KeyError((name,half))
    return BASE/(name+str(half)+'_mask.npz')


def stamp(name,half):
    modules=(b,o,o.pc,o.vd,o.cap_mask,o.geo,d.im.x)
    return signature(Path(__file__),*[Path(h.__file__) for h in modules],
                     pr.DATA/'checksums.json',pr.DATA/'sources.json',scipy.__version__,name,half)


def collect(name,half,read_only=True):
    src=path(name,half)
    if read_only and not src.exists():
        raise ValueError('run radio_uniform_data')
    data=pr.cached(src,stamp(name,half),lambda:selection(name,half))
    n=data['flow']
    if (n[0]!=2**POWER or (np.diff(n)>0).any() or n[-1]<1
        or np.unpackbits(data['bits']).sum()!=n[-1]):
        raise ArithmeticError('sky coverage')
    return data


def zone(name,dec):
    if name=='south':
        return (dec>-50.).astype(int)+(dec>=-39.5)
    if name!='north':
        raise KeyError(name)
    return np.full(len(dec),3)


def position(name,half):
    data=collect(name,half)
    ra,dec=points(name,half)
    if signature(ra,dec)!=data['coordinates'].item():
        raise ValueError('coordinates changed')
    i=np.flatnonzero(np.unpackbits(data['bits']))
    i=i[np.argsort(dec[i],kind='stable')]
    cell=rs.sky_blocks(ra[i],dec[i])
    code=8*cell+2*zone(name,dec[i])+half
    return dict(ra=ra[i],dec=dec[i],group=code)


def run():
    pr.check_inputs(b.LAYERS)
    rows=[]
    for name in AREAS:
        for h in (0,1):
            out=collect(name,h,False)
            rows.append(dict(area=name,half=h,seed=SEED+2*AREAS.index(name)+h,
               **dict(zip(PARTS,out['flow'],strict=True)),coordinates=out['coordinates'].item(),
               bytes=path(name,h).stat().st_size))
            print(name,h,out['flow'],flush=True)
    write('flow',rows)


if __name__=='__main__':
    run()
