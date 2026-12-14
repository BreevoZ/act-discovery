"""Z86. Reconcile the HEASARC projection with NASA LAMBDA v3 by source name."""
import argparse
import fcntl
import os
import signal
import numpy as np
import pandas as pd
import requests
from . import spt_inputs as p
from .compact import write_csv

f=p.f
KEY='everett20'
PATH=f.RAW/'Everett20_SPT-SZ_PS_catalog_v3.dat'
SIZE=1374610
TAG='"14f992-5a34572fff040"'
HASH='ccf4a5c9887d0286b51840471edcf0f5aaab66c3890da134a599b071861aaec4'
URL='https://lambda.gsfc.nasa.gov/data/suborbital/SPT/everett_2020/Everett20_SPT-SZ_PS_catalog_v3.dat'


def read(path=PATH):
    if path.is_symlink() or not path.is_file() or path.stat().st_size!=SIZE or f.sha(path)!=HASH:
        raise ValueError('LAMBDA version')
    v=pd.read_csv(path,sep='\t',float_precision='round_trip')
    if v.shape!=(4845,32) or not v['# SPT ID'].is_unique:
        raise ValueError('rows')
    return v.set_index('# SPT ID')


def discrepancy(z):
    return (z.pdust<.5)!=z.sync


def compare(h,v):
    """Align by name, not by latitude order or row number."""
    if set(h.name)!=set(v.index) or not h.name.is_unique or not v.index.is_unique:
        raise ValueError('SPT identity')
    z=v.loc[h.name]
    np.testing.assert_array_equal(z.Type.values,h.source_type.values)
    np.testing.assert_array_equal(z['P[alpha(150,220)>1.51]'].values,h.pdust.values)
    out=[]
    keys={'ra':'RA','dec':'DEC','spectral_index_2':'alpha(150,220)_best'}
    for j in p.BANDS:
        keys[f'snr_{j}_ghz']=f'S/N ({j} GHz)'
        keys[f'raw_flux_{j}_ghz']=f'S_raw ({j} GHz) [mJy]'
    for k,name in keys.items():
        delta=abs(z[name].values-h[k].values)
        if not np.isfinite(delta).all():
            raise ValueError('comparison inputs')
        out.append(dict(column=k,n=len(h),unequal=(delta>0.).sum(),max_error=delta.max()))
        if delta.max()>1.e-5:
            raise ArithmeticError((k,delta.max()))
    return out


def acquire():
    if os.path.lexists(PATH):
        return read()
    tmp=PATH.with_suffix('.dat.partial')
    if os.path.lexists(tmp):
        raise FileExistsError(tmp)
    h={'Accept-Encoding':'identity','If-Match':TAG,
       'User-Agent':'act-discovery/1.0 (scientific replication)'}
    f.append(key=KEY,bytes=SIZE,etag=TAG,url=URL,offset=0)
    with requests.Session() as session:
        session.trust_env=False
        with session.get(URL,headers=h,stream=True,allow_redirects=False,timeout=(18,60)) as resp:
            p.r.check_headers(resp,0,SIZE,TAG)
            data=resp.raw.read(SIZE,decode_content=False)
            if len(data)!=SIZE or resp.raw.tell()!=SIZE:
                raise ValueError('incomplete transfer')
            with tmp.open('xb') as stream:
                stream.write(data)
                stream.flush()
                os.fsync(stream.fileno())
            f.append(key=KEY,bytes=0,end=SIZE)
    v=read(tmp)
    if os.path.lexists(PATH):
        raise FileExistsError(PATH)
    os.replace(tmp,PATH)
    return v


def run():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--acquire',action='store_true')
    opt=parser.parse_args()
    if opt.acquire and 'microsoft' in os.uname().release.lower():
        if not os.getenv('ACTX_GUARD_PID') or int(os.getenv('ACTX_RESERVE_MIB','0'))<96:
            raise ValueError('use active interlock and 96 MiB')
    signal.signal(signal.SIGTERM,f.interrupt)
    with (f.RAW/'transfer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        v=acquire() if opt.acquire else read()
    h=p.read()
    tab=pd.DataFrame(compare(h,v))
    bad=h[discrepancy(h)]
    diag=[]
    for name,d in [('all',h),('dust',h[~h.sync]),('sync',h[h.sync]),('mismatch',bad)]:
        diag.append(dict(name=name,n=len(d),p_min=d.pdust.min(),p_max=d.pdust.max(),
             p_median=d.pdust.median(),peak_snr=d.maximum.median(),snr220=d.snr_220_ghz.median(),
             index_min=d.spectral_index_2.min(),index_max=d.spectral_index_2.max()))
    print(tab.to_string(index=False))
    print(pd.DataFrame(diag).to_string(index=False))
    for k,data in [('agreement',tab),('diagnostic',pd.DataFrame(diag)),
         ('mismatch',bad[['name','source_type','pdust','spectral_index_2','maximum']])]:
        write_csv(f.ROOT/'results'/('spt_release_'+k+'.csv'),data)


if __name__=='__main__':
    run()
