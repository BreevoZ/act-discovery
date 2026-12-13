"""Read only the required ACT v1 maps in memory and verify against prior sightlines."""
import gzip
import hashlib
import io
import json
import tarfile
from time import monotonic
import numpy as np
import pandas as pd
import ducc0
from astropy.io import fits
from . import lensing as L, lensing_archive as A
from .fetch import DATA,sha,raw,DERIVED

KEYS=dict(mv='baseline',tt='tonly',pol='polonly',curl='curl',diff='diff_f150_f090')
LMAX=1500
MANIFEST=DATA/'lensing_members.json'


def member(key,kind):
    return 'maps/'+key+'/'+A.NAMES[kind].format(key)


def read_verified(arc,m,meta):
    if not m.isfile() or not 0<m.size<=1_650_000_000 or m.size!=meta['bytes']:
        raise ValueError('unexpected member type or length')
    bio=io.BytesIO()
    h=hashlib.sha256()
    with arc.extractfile(m) as src:
        while chunk:=src.read(2**20):
            h.update(chunk)
            bio.write(chunk)
    if bio.tell()!=m.size or h.hexdigest()!=meta['sha256']:
        raise ValueError('bad archive member')
    bio.seek(0)
    return bio


def decode(bio,kind):
    if kind=='filter':
        return np.loadtxt(bio)
    with fits.open(bio,memmap=False) as f:
        h,a=f[1].header,f[1].data
        if kind=='mask':
            if (h['PIXTYPE']!='HEALPIX' or h['ORDERING']!='RING' or h['INDXSCHM']!='IMPLICIT'
                or h['FIRSTPIX']!=0 or h['NSIDE']!=4096):
                raise ValueError('unexpected HEALPix layout')
            v=a.field(0).ravel()
            if len(v)!=12*4096**2:
                raise ValueError('bad mask size')
            return v>.99
        if kind!='alm' or h['TUNIT1']!='l*l+l+m+1':
            raise ValueError('unexpected harmonic encoding')
        return L.index_alm(a['index'],a['real'],a['imag'],LMAX)


def release():
    start=monotonic()
    src=raw('lensing')
    if sha(src)!=json.loads((DATA/'checksums.json').read_text())['lensing']['sha256']:
        raise ValueError('lensing archive checksum')
    index=json.loads(MANIFEST.read_text())
    if len({index[member(k,'mask')]['sha256'] for k in KEYS.values()})!=1:
        raise ValueError('maps no longer have identical masks')
    want={member(k,t):(s,t) for s,k in KEYS.items() for t in ['alm','filter']}
    want[member('baseline','mask')]=('mv','mask')
    objects={}
    with gzip.open(src,'rb') as stream,tarfile.open(fileobj=stream,mode='r|',bufsize=2**20) as arc:
        for m in arc:
            name=m.name.removeprefix('./')
            if name not in want:
                continue
            k=want[name]
            if k in objects:
                raise ValueError('duplicate lensing data')
            with read_verified(arc,m,index[name]) as b:
                objects[k]=decode(b,k[1])
            print('ACT verified',*k,round(monotonic()-start,1),flush=True)
    if len(objects)!=len(want):
        raise ValueError('incomplete archive')
    return objects


def valid(sky,where):
    hp=ducc0.healpix.Healpix_Base(4096,'RING')
    return sky['mv','mask'][hp.ang2pix(where,nthreads=L.WORKERS)]


def field(sky,key,band,where,epsilon=1.e-8):
    taper=L.taper(band)
    n=len(taper)-1
    if n>LMAX:
        raise ValueError('band outside decoded harmonic range')
    support=sky[key,'filter'][:n+1]
    np.testing.assert_array_equal(support[:,0],np.arange(n+1))
    if not np.all(support[taper>0,1]==1):
        raise ValueError('unnormalized band')
    ell,a=sky[key,'alm']
    sel=ell<=n
    return L.synth(a[sel]*taper[ell[sel]],where,n,epsilon=epsilon)


def validate(sky):
    """Reference arrays from disk-backed FITS synthesis in N, not replayed here."""
    a=L.sample()
    ix=np.linspace(0,len(a)-1,3072,dtype=int)
    where=L.loc(a.ra.values[ix],a.dec.values[ix])
    result=[]
    with np.load(DERIVED/'marks_lensing.npz',allow_pickle=False) as prior:
        np.testing.assert_equal(a.id.values,prior['ids'])
        mask=valid(sky,where)
        for key,old in KEYS.items():
            np.testing.assert_equal(mask,prior[old+'_mask'][ix]>.99)
            for band in (['main','long','low'] if key=='mv' else ['main']):
                x=field(sky,key,band,where)
                truth=prior[old+'_'+band][ix]
                diff=x-truth
                scale=np.std(truth)
                if np.max(abs(diff))>2.e-5*scale:
                    raise ValueError('ACT validation failed')
                result.append(dict(map=key,band=band,points=len(ix),valid=mask.sum(),sd=scale,
                                   max_abs=np.max(abs(diff)),rms=np.std(diff),bias=diff.mean()))
    return pd.DataFrame(result)
