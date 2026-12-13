"""Z24f. Rotate the original RA stencil, keeping exact separations and galaxy positions."""
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from . import even_offsets as off,sky_shifts as masks,cap_mask,geometry
from .compact import signature,write_csv
from .pair_reference import cached,check_inputs
from .fetch import DATA

BASE=off.d.BASE/'rotation'
OUT=off.d.OUT
ANGLE=np.arange(24)*7.5
OFFSETS=off.RA[:10]
NAMES=['mask4','sources4','inpaint4']
ONE=np.array([0])
SEED=84335
CHECK=512


def rotate(ra,dec,amount,angle):
    """Rotate an offset position about its original line of sight, east toward north."""
    if abs(angle)>360. or abs(amount)>90.:
        raise ValueError('rotation')
    phi=np.deg2rad(angle)
    az=np.deg2rad(amount/60.)
    lat=np.deg2rad(dec)
    c,s=np.cos(lat),np.sin(lat)
    east=c*np.sin(az)
    north=s*c*(1.-np.cos(az))
    center=c*c*np.cos(az)+s*s
    v=east*np.cos(phi)-north*np.sin(phi)
    u=north*np.cos(phi)+east*np.sin(phi)
    alpha=ra+np.rad2deg(np.arctan2(v,c*center-s*u))
    delta=np.rad2deg(np.arcsin(np.clip(s*center+c*u,-1.,1.)))
    return alpha%360.,delta


def inputs():
    tab,q=off.d.sample()
    idx=np.flatnonzero(tab.strict.to_numpy(bool)&(q!=0.))
    idx=idx[np.argsort(tab.dec.values[idx],kind='stable')]
    return tab,q,idx


def version(idx):
    return signature(Path(__file__),Path(off.__file__),Path(masks.__file__),
         Path(masks.__file__).with_suffix('.cpp'),Path(cap_mask.__file__),Path(geometry.__file__),
         DATA/'checksums.json',off.d.key(),masks.filename('lrg'),idx,ANGLE,OFFSETS,NAMES,SEED,CHECK)


def original(tab,idx):
    a,b=masks.load('lrg',tab)
    return a[idx,1:11]>0,b[idx,1:11]


def load():
    check_inputs(NAMES)
    f,foot=masks.grid('mask4')
    h,src=masks.source()
    for key in ['NAXIS1','NAXIS2','CRVAL1','CRVAL2','CRPIX1','CRPIX2',
                'CDELT1','CDELT2','CTYPE1','CTYPE2']:
        if f[key]!=h[key]:
            raise ValueError('mask geometry')
    return f,foot,h,src


def eligibility(z):
    if z.ndim!=2 or z.dtype!=np.bool_ or z.shape[1]!=10:
        raise ValueError('near selection')
    p=z[:,::2]&z[:,1::2]
    a=off.AMOUNTS[:5]
    return (p.sum(axis=1)>=2)&((p*a).max(axis=1)>=2*np.where(p,a,9999).min(axis=1))


def bits(flag):
    return np.packbits(flag,axis=0)


def decode(data,n):
    q=np.unpackbits(data,axis=0,count=n)
    if not np.array_equal(bits(q),data):
        raise ValueError('bad padding bits')
    return q.astype(bool)


def single(geometry_data,old,ra,dec,j):
    f,foot,h,src=geometry_data
    rng=np.random.default_rng([SEED,j])
    normal=np.empty((len(ra),10),bool)
    strict=np.empty_like(normal)
    for k,amount in enumerate(OFFSETS):
        x,y=rotate(ra,dec,amount,ANGLE[j])
        wide=masks.flags(foot,f,x,y,masks.WIDE,masks.WIDE,1,ONE,4)[:,0]>0
        clear=masks.flags(src,h,x,y,masks.RADIUS,masks.WIDE,1,ONE,4)[:,0]
        normal[:,k]=wide&(clear>0)
        strict[:,k]=wide&(clear==2)
        if j==0:
            np.testing.assert_array_equal(wide,old[0][:,k])
            np.testing.assert_array_equal(clear,old[1][:,k])
        sample=rng.choice(len(x),size=CHECK,replace=False)
        for grid,header,radius,expected in [(foot,f,masks.WIDE,wide),
                     (src,h,masks.RADIUS,clear>0),(src,h,masks.WIDE,clear==2)]:
            flags=cap_mask.caps(grid,header,x[sample],y[sample],radius)
            np.testing.assert_array_equal(flags,expected[sample])
    take=np.column_stack([eligibility(normal),eligibility(strict)])
    if (take[:,1]&~take[:,0]).any():
        raise ValueError('non-nested mask')
    return dict(packed=bits(take),counts=take.sum(axis=0),angle=ANGLE[j],
                total=np.stack((normal.sum(axis=0),strict.sum(axis=0))))


def collect():
    start=monotonic()
    tab,q,ix=inputs()
    stamp=version(ix)
    old=original(tab,ix)
    ra,dec=tab.ra.values[ix],tab.dec.values[ix]
    geometry_data=None
    raw=np.zeros((len(ix),len(ANGLE),2),bool)
    records=[]
    for j,angle in enumerate(ANGLE):
        def build():
            nonlocal geometry_data
            if geometry_data is None:
                geometry_data=load()
            return single(geometry_data,old,ra,dec,j)
        z=cached(BASE/f'angle_{j:02d}.npz',signature(stamp,j),build)
        take=decode(z['packed'],len(ix))
        np.testing.assert_array_equal(take.sum(axis=0),z['counts'])
        if z['angle']!=angle or (take[:,1]&~take[:,0]).any():
            raise ValueError('angle identity')
        raw[:,j]=take
        for k,label in enumerate(['ordinary','strict']):
            original_count=raw[:,0,k].sum()
            count=int(z['counts'][k])
            overlap=int((raw[:,0,k]&take[:,k]).sum())
            records.append(dict(angle=angle,mask=label,base=len(ix),n=count,sides=z['total'][k].sum(),
                      overlap=overlap,fraction=overlap/original_count,
                      jaccard=overlap/(count+original_count-overlap),checks=3*CHECK*len(OFFSETS)))
        if geometry_data is not None:
            print('angle',angle,'support',z['counts'],'time',round(monotonic()-start,1),flush=True)
    a=np.column_stack([eligibility(old[0]&(old[1]>0)),eligibility(old[0]&(old[1]==2))])
    np.testing.assert_array_equal(a,raw[:,0])
    # Independent comparison to Z24b on the original RA direction.
    for k,clear in enumerate([old[1]>0,old[1]==2]):
        mask=np.zeros((len(ix),len(off.RA)+1),bool)
        mask[:,0]=True
        mask[:,1:11]=old[0]&clear
        np.testing.assert_array_equal(raw[:,0,k],off.select(mask,'near')[0])
    use=np.zeros((len(tab),len(ANGLE),2),bool)
    use[ix]=raw
    return tab,q,use,pd.DataFrame(records)


def run():
    _,_,_,table=collect()
    write_csv(OUT/'even_mask_geometry.csv',table)
    print(table.groupby('mask').agg({'n':['min','max'],'jaccard':['min','max']}).to_string())


if __name__=='__main__':
    run()
