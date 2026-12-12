"""W. Optical counts and multiple public spectroscopic selections with distinct weighting."""
import numpy as np
import pandas as pd
from astropy.io import fits
from .fetch import DERIVED,raw,ROOT
from .surroundings import wh_table
from .neighbor_stats import bcg_table
from .measure import sky_blocks

DOMAIN={'lrg':(.4,1.1),'cmass':(.43,.7),'dr16lrg':(.6,1.),'dr16elg':(.6,1.1),'elg':(.8,1.6)}
TRACERS=list(DOMAIN)
NEW=TRACERS[1:]
OUT=ROOT/'results'
FOLDER=DERIVED/'conditional'


def weights(t,d):
    """All main weights exclude FKP. Deep means multiplicity >= 3 for DESI only."""
    def get(k):
        return np.array(d[k],float)
    deep=np.ones(len(d),bool)
    if t in ['lrg','elg']:
        w=get('WEIGHT')
        imaging=get('WEIGHT_SYS')
        deep=get('NTILE')>=3.
    elif t in ('cmass','dr16lrg','dr16elg'):
        imaging=get('WEIGHT_SYSTOT')
        if t=='cmass':
            w=imaging*(get('WEIGHT_CP')+get('WEIGHT_NOZ')-1.)
        if t=='dr16lrg':
            w=get('WEIGHT_ALL_NOFKP')
        if t=='dr16elg':
            w=imaging*get('WEIGHT_CP')*get('WEIGHT_NOZ')
    else:
        raise ValueError('Unknown data')
    if not (np.isfinite(w).all() and np.isfinite(imaging).all() and (imaging[w>0.]>0.).all() and (w>=0.).all()):
        raise ValueError('Bad survey weight')
    return w,imaging,deep


def read(t,cap,diagnostic=False):
    lo,hi=DOMAIN[t]
    key=t+'_'+cap
    with fits.open(raw(key),memmap=True) as f:
        d=f[1].data
        w,imaging,deep=weights(t,d)
        ra,dec,z=[np.array(d[k],float) for k in ('RA','DEC','Z')]
    good=(z>lo)&(z<hi)&(w>0.)
    if not np.isfinite(ra+dec+z).all() or (abs(dec)>90.).any() or (ra<0.).any() or (ra>=360.).any():
        raise ValueError('Coordinate outside range')
    if diagnostic:
        v=w[good]
        g=z[good]
        return dict(key=key,total=len(z),nonpositive=(w<=0.).sum(),selected=good.sum(),
                    minimum=g.min(),maximum=g.max(),sumweight=v.sum(),ess=v.sum()**2/(v@v),
                    maxweight=v.max(),deep=deep[good].sum() if t in ['lrg','elg'] else np.nan)
    return pd.DataFrame(dict(ra=ra[good],dec=dec[good],z=z[good],w=w[good],imaging=imaging[good],
                             deep=deep[good],north=cap=='ngc'))


def spectra(t):
    return pd.concat([read(t,c) for c in ['ngc','sgc']],ignore_index=True)


def targets():
    a=wh_table()
    g=bcg_table(a)
    a['source']=g['source']
    a['bcg']=g['bcg']
    a['zmag']=g['zmag']
    a['w1mag']=g['w1mag']
    ok=a.Ngal.between(6,15)&a.mass.between(.47,3.)&a.z.between(.4,1.35)
    b=a.loc[ok,['id','ra','dec','z','spec','bcg','zmag','w1mag','Ngal',
                'r500','mass','source']].copy().reset_index(drop=True)
    b['logM']=np.log10(b.mass)
    b['sz']=b.spec*(b.z-.7)
    b['sb']=b.spec*(b.bcg-11.5)
    b['sm']=b.spec*b.logM
    b['logR']=np.log10(b.r500)
    assert b.id.is_unique and np.isfinite(b.values).all()
    return b


def cells(a,width=6.,offset=0.):
    return sky_blocks(a.ra.values,a.dec.values,width,offset)


def population(a,t,c,width=6.,offset=0.,minimum=500):
    lo,hi=DOMAIN[t]
    lower=round(lo+.02,6)
    upper=min(1.35,round(hi-.02,6))
    gc=cells(c,width,offset)
    ga=cells(a,width,offset)
    regions,n=np.unique(gc,return_counts=True)
    ok=a.z.between(lower,upper).values&np.isin(ga,regions[n>=minimum])
    return a[ok].reset_index(drop=True).assign(region=ga[ok]),c.assign(region=gc)


if __name__=='__main__':
    FOLDER.mkdir(exist_ok=True)
    a=targets()
    a.to_csv(FOLDER/'optical.csv',index=False)
    rows=[]
    for t in TRACERS:
        records=[read(t,c,True) for c in ['ngc','sgc']]
        q,c=population(a,t,spectra(t))
        print(t,len(q),q.region.nunique(),len(c),flush=True)
        rows.extend(records)
    df=pd.DataFrame(rows)
    print(df.round(3).to_string(index=False))
    df.to_csv(OUT/'conditional_sources.csv',index=False,float_format='%.12g')
