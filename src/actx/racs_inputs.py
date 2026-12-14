"""Bounded public RACS-low DR1 projection. Six small requests, no target lists."""
import argparse
import fcntl
import math
import os
import signal
import numpy as np
import pandas as pd
import requests
from . import fetch as f

ENDPOINT='https://casda.csiro.au/casda_vo_tools/tap/sync'
TABLE='AS110.racs_dr1_gaussians_galacticcut_v2021_08_v02'
COLUMNS=('id,gaussian_id,n_gaus,ra,dec,total_flux_gaussian,peak_flux,maj_axis,'
         'min_axis,pa,noise,s_code,separation_tile_centre')
EDGES=[-55.05,-50,-45,-40,-35,-30,-24.95]
PARTS=list(range(len(EDGES)-1))
# Independent aggregate query in research/racs_inputs.md. Declination floor,
# row count, minimum and maximum primary key.
STRIPES=np.array([
    [-56,273,37327,2443068],
    [-55,5926,36994,2443101],
    [-54,6102,18399,2443054],
    [-53,6372,17402,2441491],
    [-52,6308,17379,2404688],
    [-51,6584,17338,2404710],
    [-50,6855,17311,2404726],
    [-49,7221,17293,2404746],
    [-48,7287,17296,2405705],
    [-47,7076,17540,2462631],
    [-46,7323,72354,2462650],
    [-45,7525,72351,2462643],
    [-44,7814,72337,2462656],
    [-43,7683,72336,2462686],
    [-42,7796,72339,2462693],
    [-41,8032,14094,2462612],
    [-40,8176,14038,2410248],
    [-39,8525,14078,2410259],
    [-38,8690,14004,2410273],
    [-37,8540,13998,2410294],
    [-36,8784,13990,2410290],
    [-35,8870,10534,2417906],
    [-34,9117,10307,2418050],
    [-33,9258,10321,2418069],
    [-32,9504,10277,2418093],
    [-31,9294,10260,2418086],
    [-30,9789,10243,2418110],
    [-29,9745,10287,2459889],
    [-28,10076,58196,2460095],
    [-27,9666,58151,2460122],
    [-26,10158,58147,2460127],
    [-25,518,58137,2460059],
])
# Pins are established at initial acquisition after archived row checks.
PINS={
    0:(3072804,'d22c24e0a60eba225e7abd618f87eff2e5ad3572a4970cca6a0e8b87cb40e906'),
    1:(3482454,'3c4faa29613b3091efc26b5b1f118dde54fcd56e50a0eb6e2ebbc29a265a1ac6'),
    2:(3781584,'d10a41c02868fc9fb63814de54f572c9884ec56a9b4f675384b1bf9509b20a9f'),
    3:(4155405,'c0738703b6a8722360a1eed13fb29240f37d6e7543c7df9c24e7d860382351ae'),
    4:(4478223,'0f84afd5db615218a6d634e892a716521b7accda6377f3e4aba29f5327637fd3'),
    5:(4866699,'342219913408e3023ded3196743923d59dfd8df89b9d7a141fb6615624672cdd'),
}


def expected(j):
    if j not in PARTS:
        raise ValueError('part')
    lo,hi=EDGES[j:j+2]
    return STRIPES[(STRIPES[:,0]>=math.floor(lo))&(STRIPES[:,0]<hi)]


def count(j):
    return int(expected(j)[:,1].sum())


def cap(j):
    return count(j)*188+4096


def path(j):
    if j not in PARTS:
        raise ValueError('part')
    return f.RAW/f'casda_racs_low_v02_{j}.csv'


def query(j):
    n=count(j)
    lo,hi=EDGES[j:j+2]
    sql=(f'SELECT {COLUMNS} FROM {TABLE} WHERE dec >= {lo} AND dec < {hi} '
         'AND total_flux_gaussian >= 8 ORDER BY id')
    return dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=str(n+1),QUERY=sql)


def check(z,lo,hi,ref):
    """Check completeness after TAP serialization, including unexpected limits."""
    if (list(z.columns)!=COLUMNS.split(',') or len(z)!=ref[:,1].sum()
            or not pd.api.types.is_integer_dtype(z.id) or np.any(np.diff(z.id)<=0)):
        raise ValueError('CSV projection, row count or ordering')
    if ((z.dec<lo)|(z.dec>=hi)|(z.ra<0.)|(z.ra>=360.)|(z.total_flux_gaussian<8.)).any():
        raise ValueError('query limits')
    for name in ['ra','dec','total_flux_gaussian','n_gaus']:
        if not np.isfinite(z[name]).all():
            raise ValueError('critical field')
    if z.gaussian_id.isna().any():
        raise ValueError('missing Gaussian ID')
    x=np.floor(z.dec).astype(int)
    for band,n,imin,imax in ref:
        q=z.id[x==band]
        if len(q)!=n or q.min()!=imin or q.max()!=imax:
            raise ValueError('declination checksum')


def read(j,p=None):
    if p is None:
        p=path(j)
    if p.is_symlink() or not p.is_file() or p.stat().st_size>cap(j):
        raise ValueError('missing or oversized file')
    digest=f.sha(p)
    size=p.stat().st_size
    if (size,digest)!=PINS[j]:
        raise ValueError('input hash')
    z=pd.read_csv(p,encoding='latin1',dtype={'gaussian_id':str,'s_code':str},
                  float_precision='round_trip')
    check(z,*EDGES[j:j+2],expected(j))
    return z,(size,digest)


def collect():
    z=pd.concat([read(j)[0] for j in PARTS],ignore_index=True)
    if len(z)!=244887 or not z.id.is_unique:
        raise ValueError('duplicate key or truncation')
    return z


def stream(r,tmp,limit):
    r.raise_for_status()
    h=r.headers
    if (r.status_code!=200 or h.get('Content-Type','').split(';')[0]!='text/csv'
            or h.get('Content-Encoding','identity')!='identity'
            or int(h.get('Content-Length',0))>limit):
        raise ValueError('TAP protocol')
    size=0
    with tmp.open('xb') as buf:
        while size<limit:
            block=r.raw.read(min(131072,limit-size),decode_content=False)
            if not block:
                break
            buf.write(block)
            size+=len(block)
        buf.flush()
        os.fsync(buf.fileno())
    if size>=limit or int(h.get('Content-Length',size))!=size:
        raise ValueError('transfer bound')
    return size


def acquire(j):
    p=path(j)
    if os.path.lexists(p):
        return read(j,p)[1]
    tmp=p.with_suffix('.csv.partial')
    if os.path.lexists(tmp):
        raise FileExistsError(f'preserved partial {tmp}')
    key='racs_low_'+str(j)
    params=query(j)
    limit=cap(j)
    url=requests.Request('GET',ENDPOINT,params=params).prepare().url
    f.append(key=key,bytes=limit,url=url)
    used=limit
    try:
        with requests.Session() as session:
            session.trust_env=False
            h={'Accept-Encoding':'identity','User-Agent':'act-discovery/1.0 (scientific replication)'}
            with session.get(ENDPOINT,params=params,headers=h,timeout=(15,100),stream=True,
                            allow_redirects=False) as r:
                size=stream(r,tmp,limit)
                used=max(r.raw.tell(),size)
    finally:
        # Failures keep the entire reservation, including incomplete responses.
        f.append(key=key,bytes=used-limit,end=used)
    result=read(j,tmp)[1]
    if os.path.lexists(p):
        raise FileExistsError(p)
    os.replace(tmp,p)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--acquire',action='store_true')
    p.add_argument('--part',type=int,nargs='+',choices=PARTS)
    a=p.parse_args()
    if a.acquire and 'microsoft' in os.uname().release.lower():
        if not os.getenv('ACTX_GUARD_PID') or int(os.getenv('ACTX_RESERVE_MIB','0'))<128:
            raise ValueError('active disk interlock with 128 MiB required')
    parts=PARTS if a.part is None else sorted(set(a.part))
    signal.signal(signal.SIGTERM,f.interrupt)
    with (f.RAW/'transfer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if a.acquire and sum(cap(j) for j in parts if not path(j).exists())+f.spent()>f.LIMIT:
            raise ValueError('insufficient ledger headroom')
        for j in parts:
            pin=acquire(j) if a.acquire else read(j)[1]
            print(j,count(j),pin,'ledger',f.spent(),flush=True)


if __name__=='__main__':
    main()
