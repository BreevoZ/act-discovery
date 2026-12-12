"""N. ACT DR6 convergence and null tests at arbitrary equatorial directions."""
from time import monotonic
import numpy as np
import pandas as pd
from astropy.io import fits
import ducc0
from .fetch import DERIVED,ROOT
from .geometry import destination,ARCMIN
from .lensing_archive import VARIANTS,path
from .bridge_measure import atomic
from .mark_sample import sample

BANDS={'main':(100,200,1000,1500),'low':(100,200,600,800),'wide':(100,200,1700,2300),
       'small':(1000,1500,1700,2300),'long':(40,100,350,600)}
WORKERS=5


def loc(ra,dec):
    pos=np.deg2rad(np.column_stack([90.-dec,ra%360.]))
    if not (np.isfinite(pos).all() and np.all((pos[:,0]>=0)&(pos[:,0]<=np.pi))):
        raise ValueError('Angles outside sphere')
    return np.ascontiguousarray(pos)


def mask_values(key,ra,dec,radii=()):
    with fits.open(path(key,'mask'),memmap=True) as hdul:
        h=hdul[1].header
        assert h['PIXTYPE']=='HEALPIX' and h['ORDERING']=='RING'
        assert h['INDXSCHM']=='IMPLICIT' and h['FIRSTPIX']==0
        im=hdul[1].data.field(0).ravel()
        ns=h['NSIDE']
        assert ns==4096 and len(im)==12*ns**2
        hp=ducc0.healpix.Healpix_Base(ns,'RING')
        def mask(u,v):
            return im[hp.ang2pix(loc(u,v),nthreads=WORKERS)].astype(float)
        values=mask(ra,dec)
        result=[values]
        for r in radii:
            edge=values.copy()
            for phi in np.arange(12)*np.pi/6:
                a,b=destination(ra,dec,r,phi)
                edge=np.minimum(edge,mask(a,b))
            result.append(edge)
            values=edge
    return np.array(result)


def taper(band):
    a,b,c,d=BANDS[band]
    l=np.arange(d+1,dtype=float)
    x=np.clip((l-a)/(b-a),0.,1.)
    y=np.clip((d-l)/(d-c),0.,1.)
    return .25*(1.-np.cos(np.pi*x))*(1.-np.cos(np.pi*y))


def index_alm(raw,real,imag,maximum):
    """Check the fits codec l²+l+m+1 against healpy packed m-major indices."""
    u=raw.astype(np.int64)-1
    l=np.sqrt(u).astype(np.int64)
    m=u-l*(l+1)
    if not np.all((m>=0)&(m<=l)):
        raise ValueError('Non-physical (l,m)')
    q=l<=maximum
    l,m=l[q],m[q]
    i=l+m*(2*maximum+1-m)//2
    n=(maximum+1)*(maximum+2)//2
    if len(i)!=n or not np.all(np.bincount(i,minlength=n)==1):
        raise ValueError('Incomplete harmonic coverage')
    alm=np.empty(n,dtype=complex)
    alm.real[i]=real[q]
    alm.imag[i]=imag[q]
    ell=np.empty(n,dtype=int)
    ell[i]=l
    # The downloadable files contain NaNs at some L=0 and L=1 modes only.
    alm[ell<2]=0.
    if not np.isfinite(alm).all() or np.max(np.abs(alm[:maximum+1].imag))>1.e-10:
        raise ValueError('Invalid physical coefficients')
    return ell,alm


def read_alm(key,maximum):
    with fits.open(path(key,'alm'),memmap=True) as hdul:
        H=hdul[1]
        if H.header['TUNIT1']!='l*l+l+m+1':
            raise ValueError('Unexpected harmonic indexing convention')
        data=H.data
        return index_alm(data['index'],data['real'],data['imag'],maximum)


def synth(alm,where,maximum,epsilon=1.e-9):
    return ducc0.sht.synthesis_general(alm=alm[None,:],spin=0,lmax=maximum,loc=where,
                                       epsilon=epsilon,nthreads=WORKERS)[0]


def filtered(key,band,where):
    weight=taper(band)
    support=np.loadtxt(path(key,'filter'))
    np.testing.assert_array_equal(support[:len(weight),0],np.arange(len(weight)))
    if not np.all(support[:len(weight),1][weight>0]==1):
        raise ValueError('Filter outside released modes')
    maximum=len(weight)-1
    ell,alm=read_alm(key,maximum)
    return synth(alm*weight[ell],where,maximum)


def footprint():
    """Unit-integral heat kernel response at each scale and noise-only forecast."""
    rows=[]
    for name in BANDS:
        f=taper(name)
        ell=np.arange(len(f))
        power=(2*ell+1)/(4*np.pi)
        for key in (VARIANTS if name=='main' else ['baseline']):
            nl=np.loadtxt(path(key,'noise'))
            n=min(len(nl),len(f))
            np.testing.assert_equal(nl[:n,0],ell[:n])
            nl=nl[:n,1]
            noise=np.sqrt((power[:n]*f[:n]**2)@nl) if n==len(f) else np.nan
            for sigma in [0.,1.,2.,4.,8.,16.,32.]:
                transfer=np.exp(-.5*ell*(ell+1)*(sigma*ARCMIN)**2)
                rows.append(dict(band=name,map=key,sigma=sigma,point_response=(power*f)@transfer,
                                 mean_ell=(power*f)@ell/np.sum(power*f),noise=noise))
    return pd.DataFrame(rows)


def measure(a):
    start=monotonic()
    ra,dec=a.ra.values,a.dec.values
    where=loc(ra,dec)
    b={}
    for key in VARIANTS:
        radii=(15.,30.,60.) if key=='baseline' else ()
        m=mask_values(key,ra,dec,radii)
        for name,values in zip([key+'_mask']+['mask_15','mask_30','mask_60'],m):
            b[name]=values
        print(key,'center mask',sum(m[0]>.99),'time',round(monotonic()-start,2),flush=True)
        for band in (BANDS if key=='baseline' else ['main']):
            out=filtered(key,band,where)
            assert np.isfinite(out).all()
            print(key,band,'seconds',round(monotonic()-start,2),flush=True)
            b[key+'_'+band]=out
    return b


def main():
    a=sample()
    b=measure(a)
    atomic(DERIVED/'marks_lensing.npz',ids=a.id.values,**b)
    mask=np.array([np.sum(b[k+'_mask']>.99) for k in VARIANTS])
    table=footprint()
    table['in_mask']=table['map'].map(dict(zip(VARIANTS,mask)))
    table.to_csv(ROOT/'results/mark_filters.csv',index=False,float_format='%.11g')


def read(a):
    with np.load(DERIVED/'marks_lensing.npz') as z:
        np.testing.assert_equal(z['ids'],a.id.values)
        return {k:z[k] for k in z.files if k!='ids'}


if __name__=='__main__':
    main()
