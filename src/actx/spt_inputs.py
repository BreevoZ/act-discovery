"""Z86. Read the fixed NASA HEASARC SPT-SZ point-source table, keeping both labels."""
import argparse
import fcntl
import gzip
import io
import os
import signal
import numpy as np
import pandas as pd
import requests
from . import radio_inputs as r

f=r.f
KEY='sptszspsc'
PATH=f.RAW/('heasarc_'+KEY+'.tdat.gz')
SIZE=540234
TAG='"83e4a-5d74fb469775a"'
HASH='8d20781597b89780464489a0f048831b1b829bcc2df4b5596804497dae2a9c37'
BODY=1279095
BANDS=[95,150,220]


def verify(z):
    if len(z)!=4845 or not z.name.is_unique:
        raise ValueError('SPT rows')
    if not (((z.ra>=0.)&(z.ra<360.)&(z.dec>=-90.)&(z.dec<=90.)).all() and
            z.extended_flag.isin(['Y','N']).all()):
        raise ValueError('SPT geometry')
    sn=z[[f'snr_{k}_ghz' for k in BANDS]].values
    if not np.isfinite(sn).all() or (sn.max(axis=1)<4.5).any():
        raise ValueError('SPT threshold')
    sync=z.source_type=='sync'
    pdust=z.frac_sippd_gt_threshold
    if sync.sum()!=3980 or (z.source_type=='dust').sum()!=865 or not pdust.between(0.,1.).all():
        raise ValueError('SPT classification')
    if (sync!=(pdust<.5)).sum()!=114:
        raise ValueError('SPT posterior mismatch count')
    return z.assign(sync=sync,pdust=pdust,maximum=sn.max(axis=1),extended=z.extended_flag=='Y')


def read(p=PATH):
    if p.is_symlink() or not p.is_file() or p.stat().st_size!=SIZE or f.sha(p)!=HASH:
        raise ValueError('unverified SPT input')
    with gzip.open(p,'rb') as stream:
        raw=stream.read(BODY+1)
    if len(raw)!=BODY:
        raise ValueError('expanded length')
    lines=raw.splitlines()
    start=lines.index(b'<DATA>')
    keys=[w[6:].split(b']',1)[0].decode('ascii') for w in lines[:start] if w.startswith(b'field[')]
    entries=lines[start+1:lines.index(b'<END>')]
    if len(set(keys))!=34 or any(w.count(b'|')!=len(keys) or w[-1:]!=b'|' for w in entries):
        raise ValueError('archive layout')
    data=b'\n'.join(w[:-1] for w in entries)
    z=pd.read_csv(io.BytesIO(data),sep='|',names=keys,float_precision='round_trip')
    return verify(z)


def acquire():
    if os.path.lexists(PATH):
        return read()
    tmp=PATH.with_suffix('.gz.partial')
    if os.path.lexists(tmp):
        raise FileExistsError(tmp)
    url=r.SERVER+PATH.name
    h={'Accept-Encoding':'identity','If-Match':TAG,
       'User-Agent':'act-discovery/1.0 (scientific replication)'}
    f.append(key=KEY,bytes=SIZE,etag=TAG,url=url,offset=0)
    with requests.Session() as session:
        session.trust_env=False
        with session.get(url,headers=h,stream=True,allow_redirects=False,timeout=(18,60)) as resp:
            r.check_headers(resp,0,SIZE,TAG)
            data=resp.raw.read(SIZE,decode_content=False)
            if len(data)!=SIZE or resp.raw.tell()!=SIZE:
                raise ValueError('incomplete transfer')
            with tmp.open('xb') as stream:
                stream.write(data)
                stream.flush()
                os.fsync(stream.fileno())
            f.append(key=KEY,bytes=0,end=SIZE)
    z=read(tmp)
    if os.path.lexists(PATH):
        raise FileExistsError(PATH)
    os.replace(tmp,PATH)
    return z


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--acquire',action='store_true')
    opt=p.parse_args()
    if opt.acquire and 'microsoft' in os.uname().release.lower():
        if not os.getenv('ACTX_GUARD_PID') or int(os.getenv('ACTX_RESERVE_MIB','0'))<192:
            raise ValueError('use disk interlock and 192 MiB')
    signal.signal(signal.SIGTERM,f.interrupt)
    with (f.RAW/'transfer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        z=acquire() if opt.acquire else read()
        print(KEY,HASH,'rows',len(z),'ledger',f.spent(),flush=True)
        print(pd.crosstab(z.source_type,z.pdust<.5))


if __name__=='__main__':
    main()
