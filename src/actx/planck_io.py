"""X. Read the data-only Planck PR4 PR3-like release and check frame and mean field."""
from functools import lru_cache
import tarfile
import json
import gzip
import io
import hashlib
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as units
from scipy.spatial import cKDTree
import ducc0
from .fetch import raw,DATA,sha,DERIVED,ROOT
from .lensing import index_alm,loc,read_alm,mask_values,taper,synth,WORKERS
from .lensing_archive import path
from .scale_fields import beam
from .bridge_measure import atomic
from .robustness import xyz

OUT=ROOT/'results'
FOLDER=DERIVED/'pr4'
VARIANTS=['MV','TT','PP']
CAP=2048
RES=2048
COARSE=128
# ICRS -> Galactic. Compare numerically to an independent Astropy transformation.
ROT=np.array([[-.0548755604162154,-.8734370902348850,-.4838350155487132],
              [ .4941094278755837,-.4448296299600112, .7469822444972189],
              [-.8676661490190047,-.1980763734312015, .4559837761750669]])


def galactic(ra,dec):
    u=xyz(np.atleast_1d(ra),np.atleast_1d(dec))@ROT.T
    return np.ascontiguousarray(np.column_stack([np.arctan2(np.hypot(u[:,0],u[:,1]),u[:,2]),
                                                np.arctan2(u[:,1],u[:,0])%(2.*np.pi)]))


def verify_rotation(ra,dec):
    p=SkyCoord(ra*units.deg,dec*units.deg,frame='icrs').galactic.cartesian
    y=xyz(ra,dec)@ROT.T
    difference=np.linalg.norm(p.xyz.value.T-y,axis=1).max()
    assert difference<2.e-7
    return difference


def members():
    a={f'PR4_variations/PR42018like_klm_{f}_{k}.fits':(k,f)
       for k in VARIANTS for f in ['dat','mf']}
    a['PR4_variations/mask.fits.gz']=('mask','mask')
    return a


def unpack():
    src=raw('pr4')
    assert sha(src)==json.loads((DATA/'checksums.json').read_text())['pr4']['sha256']
    FOLDER.mkdir(exist_ok=True)
    want=members()
    rows=[]
    seen=set()
    with tarfile.open(src,mode='r:') as arc:
        for m in arc:
            if m.name not in want:
                continue
            if not m.isfile() or m.name in seen or m.size>43_000_000:
                raise ValueError('Unexpected member')
            seen.add(m.name)
            k,f=want[m.name]
            with arc.extractfile(m) as stream:
                buf=stream.read()
            assert len(buf)==m.size
            row=dict(filename=m.name,sha256=hashlib.sha256(buf).hexdigest(),size=m.size)
            if f=='mask':
                with gzip.GzipFile(fileobj=io.BytesIO(buf)) as stream:
                    buf=stream.read(55_000_000)
                assert len(buf)<55_000_000
            with fits.open(io.BytesIO(buf),memmap=False) as h:
                head=h[1].header
                a=h[1].data
                if f=='mask':
                    assert (head['PIXTYPE']=='HEALPIX' and head['ORDERING']=='RING'
                            and head['INDXSCHM']=='IMPLICIT' and head['NSIDE']==RES)
                    image=a.field(0).ravel()
                    assert image.shape==(12*RES**2,) and image.dtype==bool
                    atomic(FOLDER/'mask.npz',mask=image)
                    row['retained']=image.mean()
                else:
                    assert head['TUNIT1']=='l*l+l+m+1'
                    ell,p=index_alm(a['index'],a['real'],a['imag'],CAP)
                    atomic(FOLDER/f'{f}_{k}.npz',alm=p,ell=ell.astype(np.int16))
            rows.append(row)
    assert seen==set(want)
    pd.DataFrame(rows).to_csv(OUT/'pr4_members.csv',index=False,float_format='%.12g')


def coefficients(k,maximum=600,source='dat'):
    if k not in VARIANTS or not 2<=maximum<=CAP or source not in ('dat','mf'):
        raise ValueError('Bad coefficient request')
    with np.load(FOLDER/f'{source}_{k}.npz') as z:
        ell=z['ell'].astype(int)
        sel=ell<=maximum
        return ell[sel],z['alm'][sel]


@lru_cache(maxsize=1)
def load_mask():
    with np.load(FOLDER/'mask.npz') as z:
        return ducc0.healpix.Healpix_Base(RES,'RING'),z['mask']


def mask(where):
    h,v=load_mask()
    return v[h.ang2pix(where,nthreads=WORKERS)]


def coarse_mask():
    """The set of coarse equal-area pixels containing any positive fine-mask pixel."""
    with fits.open(path('baseline','mask'),memmap=True) as f:
        h=f[1].header
        assert h['ORDERING']=='RING' and h['NSIDE']==4096
        v=f[1].data.field(0).ravel()
        hp=ducc0.healpix.Healpix_Base(4096,'RING')
        active=np.zeros(12*COARSE**2,bool)
        for j in range(0,len(v),2**22):
            pix=np.flatnonzero(v[j:j+2**22]>0.)+j
            if len(pix):
                parent=hp.ring2nest(pix,nthreads=WORKERS)//((4096//COARSE)**2)
                active[parent]=True
    atomic(FOLDER/'act_parent.npz',nside=COARSE,positive=active)


@lru_cache(maxsize=1)
def outside_tree():
    with np.load(FOLDER/'act_parent.npz') as z:
        assert z['nside']==COARSE
        h=ducc0.healpix.Healpix_Base(COARSE,'NEST')
        v=h.pix2vec(np.flatnonzero(z['positive']),nthreads=WORKERS)
    return cKDTree(v),float(h.max_pixrad())


def buffer(ra,dec):
    """Lower bound on angular separation in degrees from every ACT lensing mask pixel."""
    tree,r=outside_tree()
    d=tree.query(xyz(ra,dec),workers=WORKERS)[0]
    return np.rad2deg(2.*np.arcsin(.5*d)-r)


def mean_fields():
    stats=[]
    for k in VARIANTS:
        ell,d=coefficients(k,CAP,'dat')
        _,m=coefficients(k,CAP,'mf')
        w=np.full(len(ell),2.)
        w[:CAP+1]=1.
        bins=[2,20,40,100,350,600,1000,1600,2049]
        for lo,hi in zip(bins,bins[1:]):
            active=(ell>=lo)&(ell<hi)
            U=np.array([d[active],m[active]])
            V=((U*w[active])@U.conj().T).real/w[active].sum()
            stats.append(dict(field=k,lo=lo,hi=hi,projection=V[0,1]/V[1,1],
                corr=V[0,1]/np.sqrt(V[0,0]*V[1,1]),Cl_data=V[0,0],Cl_mf=V[1,1],cross=V[0,1]))
    pd.DataFrame(stats).to_csv(OUT/'pr4_mean_fields.csv',index=False,float_format='%.12g')


def filtered(ell,p,where):
    return synth(p*beam(ell)*taper('long')[ell],where,600)


def sky_test(nside=128):
    hp=ducc0.healpix.Healpix_Base(nside,'RING')
    x=hp.pix2ang(np.arange(12*nside*nside),nthreads=WORKERS)
    ra=np.rad2deg(x[:,1])
    dec=90.-np.rad2deg(x[:,0])
    delta=verify_rotation(ra[::7],dec[::7])
    act=mask_values('baseline',ra,dec)[0]
    guard=buffer(ra,dec)
    assert (guard[act>0.]<=0.).all()
    g=galactic(ra,dec)
    lat=abs(90.-np.rad2deg(g[:,0]))
    ok=mask(g)
    both=(act>.99)&ok
    inside=(act>.99)&ok&mask(x)
    ref=filtered(*read_alm('baseline',600),x)
    rows=[]
    for k in VARIANTS:
        ell,p=coefficients(k)
        v=filtered(ell,p,g)
        alt=filtered(ell,p,x)
        mf=filtered(*coefficients(k,source='mf'),g)
        for name,h in [('all',both),('common_orientations',inside),('beyond',guard>1.)]:
            overlap=(act>.99) if name!='beyond' else ok
            s=overlap&h
            rows.append(dict(field=k,sample=name,n=s.sum(),angle_error_rad=delta,sky=ok.mean(),
                retained_plane=ok[lat<10.].mean(),retained_pole=ok[lat>50.].mean(),
                corr=np.corrcoef(ref[s],v[s])[0,1],wrong=np.corrcoef(ref[s],alt[s])[0,1],
                sd_act=ref[s].std(),sd_planck=v[s].std(),sd_mf=mf[s].std(),
                cov=np.cov(ref[s],v[s])[0,1]))
    frame=pd.DataFrame(rows)
    print(frame[['field','sample','n','retained_plane','retained_pole','corr','wrong','sd_act',
                 'sd_planck','sd_mf']].round(5).to_string(index=False))
    frame.to_csv(OUT/'pr4_sky.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    unpack()
    mean_fields()
    coarse_mask()
    sky_test()
