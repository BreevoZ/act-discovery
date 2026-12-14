"""Z101. RACS-mid 25 arcsec source projection with strict use of the existing ledger."""
import argparse
import hashlib
import io
import fcntl
import math
import os
import signal
import numpy as np
import pandas as pd
import requests
from . import racs_inputs as a

f=a.f
TABLE='AS110.racs_mid_25arcsec_sources_v01'
COLUMNS='id,ra,dec_corr,total_flux,peak_flux,flag,s_code'
ORIGINAL='id,ra,dec_corr,total_flux,peak_flux,noise,flag,s_code,e_total_flux_pybdsf,scan_start_mjd'
SPLIT=1649299
N_PREFIX=17902
PARTIAL=(2574906,'1e3a317414f58caf6ad657e50080631dd2a0d574ab1c902e14b6df39b22e51da')
PREFIX=(2574890,'ef802973d9f6d7a769ce16c822c7ade0b3b6ffa5b0eaa1171637cfe28ccdebe4')
EDGES,PARTS=a.EDGES,a.PARTS
STRIPES=np.array([
    [-56,208,29418,2125985],
    [-55,4447,29148,2125941],
    [-54,4538,27201,2127722],
    [-53,4707,27174,2127789],
    [-52,4631,27176,2127805],
    [-51,4840,27154,2127796],
    [-50,4989,27157,2127818],
    [-49,5049,25271,2129707],
    [-48,5083,25278,2129719],
    [-47,5099,25245,2129761],
    [-46,5314,25249,2129760],
    [-45,5396,23574,2131311],
    [-44,5510,23593,2131422],
    [-43,5528,23580,2131454],
    [-42,5545,23556,2131462],
    [-41,5667,785,2131465],
    [-40,5665,174,2131155],
    [-39,5745,12,2112828],
    [-38,5792,20,2112839],
    [-37,5854,7,2112841],
    [-36,5906,1,2132802],
    [-35,5836,498,2133183],
    [-34,6102,21586,2133364],
    [-33,6115,21609,2133355],
    [-32,6296,21603,2133366],
    [-31,6190,19793,2140013],
    [-30,6508,19753,2140232],
    [-29,6496,19750,2140176],
    [-28,6660,19760,2140242],
    [-27,6456,19745,2153751],
    [-26,6659,20099,2154542],
    [-25,336,40595,2154457],
])
PINS={
    0:(477717,'50886dac5cf1449653529af211f273bc6221ace5740fae81f1a3e8d6a13c92d5'),
    1:(2221595,'22a9db963295a7612bbf269ae23338d1716add4b21660c5fb7f8768c19d9d2ba'),
    2:(2404971,'812f33fe431c4c372bc7d8034c1cab8e89a5c1eabb62abf0583d68227540a4e6'),
    3:(2517436,'530931530afb871b2bb3fa38812f0bf8d49f9a26b396883c75fd004da0c0be06'),
    4:(2661015,'9746434d570c1122d572e423e9ee1a63901848453229600a2b31434886346653'),
    5:(2893225,'091a1d28c0d4ffd21dd4562a867fc8cdeb0afe2cc669cc6af9163299e18d86ed'),
}


def expected(j):
    if j not in PARTS:
        raise ValueError('part')
    lo,hi=EDGES[j:j+2]
    return STRIPES[(STRIPES[:,0]>=math.floor(lo))&(STRIPES[:,0]<hi)]


def count(j):
    return int(expected(j)[:,1].sum())


def cap(j):
    return (count(j)-(N_PREFIX if j==0 else 0))*104+4096


def path(j):
    if j not in PARTS:
        raise ValueError('part')
    suffix='_tail' if j==0 else ''
    return f.RAW/f'casda_racs_mid25_v01_{j}{suffix}.csv'


def prefix_path():
    return f.RAW/'casda_racs_mid25_v01_0_prefix.csv'


def partial_path():
    return f.RAW/'casda_racs_mid25_v01_0.csv.partial'


def query(j,head=False):
    if j!=0 and head:
        raise ValueError('only first part has a split')
    n=count(j)
    lo,hi=EDGES[j:j+2]
    extra=''
    if j==0:
        n=N_PREFIX if head else n-N_PREFIX
        extra=f" AND id {'<=' if head else '>'} {SPLIT}"
    fields=ORIGINAL if head else COLUMNS
    sql=(f'SELECT {fields} FROM {TABLE} WHERE dec_corr >= {lo} AND dec_corr < {hi} '
         f'AND total_flux >= 8{extra} ORDER BY id')
    return dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=str(n+1),QUERY=sql)


def prefix(path_override=None):
    """Honor complete records of the original capped response. Verify the whole file first."""
    capped=path_override is None and os.path.lexists(partial_path())
    p=path_override if path_override is not None else (partial_path() if capped else prefix_path())
    if p.is_symlink() or not p.is_file() or (p.stat().st_size,f.sha(p))!=(PARTIAL if capped else PREFIX):
        raise ValueError('unrecognized first segment')
    b=p.read_bytes()
    if capped:
        left,right=b.rsplit(b'\n',1)
        if right!=b'1649304,276.7294':
            raise ValueError('prefix tail')
        b=left+b'\n'
    if (len(b),hashlib.sha256(b).hexdigest())!=PREFIX:
        raise ValueError('complete lines')
    z=parse(io.BytesIO(b),ORIGINAL)
    if len(z)!=N_PREFIX or z.id.max()!=SPLIT:
        raise ValueError('prefix selection')
    return z[COLUMNS.split(',')]


def parse(p,columns):
    z=pd.read_csv(p,encoding='latin1',dtype={'s_code':str},float_precision='round_trip')
    if list(z.columns)!=columns.split(','):
        raise ValueError('columns')
    return z


def check(z,lo,hi,ref):
    if (list(z.columns)!=COLUMNS.split(',') or len(z)!=ref[:,1].sum()
            or not pd.api.types.is_integer_dtype(z.id) or np.any(np.diff(z.id)<=0)):
        raise ValueError('CSV projection, row count or ordering')
    if ((z.dec_corr<lo)|(z.dec_corr>=hi)|(z.ra<0.)|(z.ra>=360.)|(z.total_flux<8.)).any():
        raise ValueError('query limits')
    if not np.isfinite(z[['ra','dec_corr','total_flux','flag']].values).all():
        raise ValueError('critical field')
    if not z.flag.isin([0,1,2]).all() or z.s_code.isna().any():
        raise ValueError('missing labels')
    x=np.floor(z.dec_corr).astype(int)
    for band,n,imin,imax in ref:
        q=z.id[x==band]
        if len(q)!=n or q.min()!=imin or q.max()!=imax:
            raise ValueError('declination checksum')


def read(j,p=None):
    if p is None:
        p=path(j)
    if p.is_symlink() or not p.is_file() or p.stat().st_size>cap(j):
        raise ValueError('missing or oversized file')
    pin=(p.stat().st_size,f.sha(p))
    if pin!=PINS[j]:
        raise ValueError('input hash')
    z=parse(p,COLUMNS)
    if j==0:
        if z.id.min()!=1649304 or z.id.min()<=SPLIT:
            raise ValueError('continuation id')
        z=pd.concat([prefix(),z],ignore_index=True)
    check(z,*EDGES[j:j+2],expected(j))
    return z,pin


def collect():
    z=pd.concat([read(j)[0] for j in PARTS],ignore_index=True)
    if len(z)!=169167 or not z.id.is_unique or z.id.min()!=1 or z.id.max()!=2154542:
        raise ValueError('aggregate mismatch')
    return z


def acquire(j,head=False):
    if head and j!=0:
        raise ValueError('only first part has a split')
    p=prefix_path() if head else path(j)
    if head and (os.path.lexists(p) or os.path.lexists(partial_path())):
        prefix()
        return PREFIX
    if not head and os.path.lexists(p):
        return read(j,p)[1]
    tmp=p.with_suffix('.csv.partial')
    if os.path.lexists(tmp):
        raise FileExistsError(f'preserved partial {tmp}')
    key='racs_mid25_'+('prefix' if head else 'tail' if j==0 else str(j))
    params=query(j,head)
    limit=PREFIX[0]+4096 if head else cap(j)
    url=requests.Request('GET',a.ENDPOINT,params=params).prepare().url
    f.append(key=key,bytes=limit,url=url)
    used=limit
    try:
        with requests.Session() as session:
            session.trust_env=False
            h={'Accept-Encoding':'identity','User-Agent':'act-discovery/1.0 (scientific replication)'}
            with session.get(a.ENDPOINT,params=params,headers=h,timeout=(15,100),stream=True,
                            allow_redirects=False) as res:
                size=a.stream(res,tmp,limit)
                used=max(res.raw.tell(),size)
    finally:
        f.append(key=key,bytes=used-limit,end=used)
    if head:
        prefix(tmp)
        pin=PREFIX
    else:
        pin=read(j,tmp)[1]
    if os.path.lexists(p):
        raise FileExistsError(p)
    os.replace(tmp,p)
    return pin


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--acquire',action='store_true')
    parser.add_argument('--part',type=int,nargs='+',choices=PARTS)
    opt=parser.parse_args()
    if opt.acquire and 'microsoft' in os.uname().release.lower():
        if not os.getenv('ACTX_GUARD_PID') or int(os.getenv('ACTX_RESERVE_MIB','0'))<128:
            raise ValueError('active disk guard and 128 MiB required')
    parts=PARTS if opt.part is None else sorted(set(opt.part))
    signal.signal(signal.SIGTERM,f.interrupt)
    with (f.RAW/'transfer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        first=(0 in parts and not any(os.path.lexists(p) for p in [partial_path(),prefix_path()]))
        need=sum(cap(j) for j in parts if not path(j).exists())+(PREFIX[0]+4096 if first else 0)
        if opt.acquire and need+f.spent()>f.LIMIT:
            raise ValueError('insufficient ledger headroom')
        if 0 in parts and opt.acquire:
            acquire(0,True)
        for j in parts:
            pin=acquire(j) if opt.acquire else read(j)[1]
            print(j,count(j),pin,'ledger',f.spent(),flush=True)
        if parts==PARTS:
            t=collect()
            print('verified',len(t),t.id.min(),t.id.max(),flush=True)


if __name__=='__main__':
    main()
