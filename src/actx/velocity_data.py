"""Z1. Preselect ACT sightlines using the individual DR6.02 mask coordinate systems."""
from time import monotonic
import numpy as np
import pandas as pd
from astropy.io import fits
from .cap_mask import prefix,caps
from .conditional_data import DOMAIN,weights,raw,OUT,cells
from .tracer_pair import atomic
from .fetch import DERIVED
from .linear import radial

PIVOT=dict(lrg=.75,elg=1.20,cmass=.57)
FOLDER=DERIVED/'velocity'
RADIUS=3.7
WIDE=9.5
MINIMUM=300


def catalog(tag):
    lo,hi=DOMAIN[tag]
    parts=[]
    for j,side in enumerate(['ngc','sgc']):
        with fits.open(raw(tag+'_'+side),memmap=True) as hdul:
            d=hdul[1].data
            z=np.array(d['Z'],float)
            w,imaging,deep=weights(tag,d)
            k=(z>lo)&(z<hi)&(w>0.)
            tab=pd.DataFrame(dict(id=(j*10**9+np.flatnonzero(k)),north=j==0,weight=w[k],deep=deep[k],
                    ra=np.array(d['RA'][k],float),dec=np.array(d['DEC'][k],float),z=z[k]))
            if tag in ['lrg','elg']:
                tab['tile']=np.minimum(np.array(d['NTILE'][k],int),4)+10*(d['PHOTSYS'][k]=='N').astype(int)
                tab['kind']=tab.tile+20*(d['FRAC_TLOBS_TILES'][k]>=.9).astype(int)
            else:
                tab['tile']=0
                tab['kind']=0
            parts.append(tab)
    d=pd.concat(parts,ignore_index=True)
    assert d.id.is_unique and np.isfinite(d[['ra','dec','z','weight']]).all().all()
    return d


def grid(key):
    with fits.open(raw(key),memmap=True,do_not_scale_image_data=True) as f:
        im=f[0].data
        hdr=f[0].header.copy()
        if key=='mask4':
            p=prefix(im,.99)
        elif key in ['inpaint4','sources4']:
            if hdr.get('BZERO')!= -128 or hdr.get('BSCALE')!=1 or im.min()!=128 or im.max()!=129:
                raise ValueError('Unexpected source mask convention')
            assert (im[::32,::32]==128).mean()>.89
            p=prefix(im==128,.99)
        else:
            raise ValueError(key)
    return hdr,p


def check(header,g,tab,r):
    dec=tab.dec.to_numpy()
    index=np.argsort(dec,kind='stable')
    keep=np.zeros(len(tab),bool)
    keep[index]=caps(g,header,tab.ra.values[index],dec[index],r)
    return keep


def path(tag):
    return FOLDER/f'galaxies_{tag}.npz'


def sample(tag):
    with np.load(path(tag)) as d:
        a=pd.DataFrame({k:d[k] for k in d.files})
    if not a.id.is_unique or a.block.value_counts().min()<MINIMUM:
        raise ValueError('Missing support')
    return a


def main():
    FOLDER.mkdir(parents=True,exist_ok=True)
    start=monotonic()
    samples={}
    summary={}
    h,g=grid('mask4')
    for tag in PIVOT:
        d=catalog(tag)
        valid=check(h,g,d,WIDE)
        summary[tag]=dict(survey=tag,original=len(d),wide=valid.sum())
        samples[tag]=d.loc[valid].reset_index(drop=True)
        print(tag,len(d),len(samples[tag]),round(monotonic()-start,1),flush=True)
        del d
    del g
    for key in ['inpaint4','sources4']:
        h,g=grid(key)
        for tag,d in list(samples.items()):
            keep=check(h,g,d,RADIUS)
            d=d.loc[keep].reset_index(drop=True)
            d[key+'_wide']=check(h,g,d,WIDE)
            samples[tag]=d
            summary[tag][key]=len(d)
            print(tag,key,len(d),round(monotonic()-start,1),flush=True)
        del g
    for tag,d in samples.items():
        d['strict']=d.inpaint4_wide&d.sources4_wide
        d['block']=cells(d)
        count=d.groupby('block').id.transform('size')
        d=d.loc[count>=MINIMUM].reset_index(drop=True)
        d['chi']=radial()(d.z.values)
        summary[tag].update(used=len(d),groups=d.block.nunique(),maximum=d.block.value_counts().max(),
                         north=d.north.sum(),strict=d.strict.sum(),median_z=d.z.median(),pivot=PIVOT[tag])
        atomic(path(tag),**{k:d[k].to_numpy() for k in d})
    table=pd.DataFrame(summary.values())
    print(table.to_string(index=False))
    table.to_csv(OUT/'velocity_selection.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()

