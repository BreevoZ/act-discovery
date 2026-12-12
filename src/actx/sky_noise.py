"""Measure translated-sky control filters and estimate noise contractions for B."""
import numpy as np
import pandas as pd
from .measure import read_sample,ring_data,mask_extrema,load,annulus,PRIMARY
from .dipole import response,external_weight
from .inference import phase,weight,summarize
from .geometry import destination
from .fetch import DERIVED,ROOT


def positions(df,n=24,seed=72013,lo=50,hi=95):
    """Offset in a local annulus, with no rejection based on map signal."""
    rng=np.random.default_rng(seed)
    a=df.RA_XFIT.to_numpy()
    d=df.DEC_XFIT.to_numpy()
    r=df.theta.to_numpy()
    # The closest target is at least two full cutout radii away.
    phi=(np.arange(n)[:,None]+rng.random(len(a)))*2*np.pi/n
    dist=np.sqrt(rng.uniform(lo**2,hi**2,size=phi.shape))
    ra,dec=destination(a,d,dist,phi)
    mask=mask_extrema('mask',ra.ravel(),dec.ravel(),np.tile(2*r,n))[:,0].reshape(phi.shape)
    return ra,dec,mask>.99


def filters(c):
    return np.stack((*response(c,(0,.5)),*response(c,(.5,1.3))),axis=-1)


def polynomials(h):
    di,ui,vi,do,uo,vo=np.moveaxis(h,-1,0)
    ui,uo=ui.real,uo.real
    det=ui**2-abs(vi)**2
    a=ui*di-vi*di.conj()
    return dict(scalar=ui*do-uo*di,tensor=det*do-uo*a-vo*a.conj(),
                ds=ui*uo,dt=det*uo)


def correct(h,noise):
    """Subtract quadratic/cubic contributions via antithetic injection.

    For a cubic polynomial F, averaging F(h+n) and F(h-n) removes odd powers
    of n. This estimates the term linear in the actual map and quadratic in n.
    Also subtract the measured mean of F(n) (odd leakage or third moment).
    """
    obj=polynomials(h)
    sky=polynomials(noise)
    plus,minus=polynomials(h+noise),polynomials(h-noise)
    return {k:2*v-np.nanmean((plus[k]+minus[k])/2,axis=0)-
            (np.nanmean(sky[k],axis=0) if k in ('tensor','dt') else 0.)
            for k,v in obj.items()}


def extract(df):
    ra,dec,inside=positions(df)
    print('Masked fraction',1-inside.mean(),'valid count range',inside.sum(axis=0).min(),inside.sum(axis=0).max(),flush=True)
    terms=[]
    modes=[]
    for k,(a,d,ok) in enumerate(zip(ra,dec,inside)):
        c=ring_data('y',a[ok],d[ok],df.theta.to_numpy()[ok],maximum=4)
        y=np.full((len(df),6),np.nan+0j)
        y[ok]=filters(c)
        z=np.full((len(df),5),np.nan+0j)
        z[ok]=annulus(c)
        terms.append(y)
        modes.append(z)
        if (k+1)%6==0:
            print(k+1,'of',len(ra),flush=True)
    np.savez(DERIVED/'offsets.npz',detuid=np.asarray(df.DETUID,dtype=str),h=terms,m=modes,
             ok=inside,ra=ra,dec=dec)


def evaluate(df):
    x=np.load(DERIVED/'offsets.npz')
    assert np.array_equal(df.DETUID,x['detuid'])
    h=filters(load('y',df))
    n=x['h']
    good=x['ok'].sum(axis=0)>=8
    h=h[good]
    n=n[:,good]
    a=df.loc[good]
    w=weight(a)
    p=phase(a,'SLOSH')
    rows=[]
    for key,sel in [('all',np.ones(len(a),bool)),('test',a.holdout.values)]:
        def add(label,x,w,den=None):
            row=summarize(x[sel],w[sel],a.block.values[sel])
            if den is not None:
                f=summarize(x[sel],w[sel],a.block.values[sel],denom=den[sel])
                row.update(shift=f['mean'],shift_se=f['se'])
            rows.append(dict(sample=key,measure=label,**row))
        for m,name in enumerate(PRIMARY,1):
            blank=np.nanmean(x['m'][:,good,m],axis=0)*phase(a,name).conj()
            add('offset_'+name,blank.real,w)
        for k,order,den in [('scalar',2,'ds'),('tensor',3,'dt')]:
            wb=external_weight(a,order)*a.SLOSH.values
            raw=polynomials(h)
            corrected=correct(h,n)
            blank=polynomials(n)
            add('raw_'+k,(raw[k]*p.conj()).real,wb,raw[den])
            add('offset_'+k,(np.nanmean(blank[k],axis=0)*p.conj()).real,wb)
            add('adjusted_'+k,(corrected[k]*p.conj()).real,wb,corrected[den])
            add('difference_'+k,((corrected[k]-raw[k])*p.conj()).real,wb)
    out=pd.DataFrame(rows)
    out.to_csv(ROOT/'results/sky_noise.csv',index=False,float_format='%.9g')
    print(out[['sample','measure','n','mean','se','snr','shift','shift_se']].round(5).to_string(index=False))


if __name__=='__main__':
    df=read_sample()
    extract(df)
    evaluate(df)
