"""Z85. Hash-pinned RACS-low2 projection with strict use of the existing ledger."""
import argparse
import fcntl
import math
import os
import signal
import numpy as np
import pandas as pd
import requests
from . import racs_inputs as a

f=a.f
TABLE='AS110.racs_low2_v02'
COLUMNS=('id,field_id,ra,dec_corr,total_flux,peak_flux,e_total_flux,e_total_flux_pybdsf,'
         'noise,psf_maj,psf_min,tile_sep,dc_maj_axis,s_code,flag,dec')
EDGES,PARTS=a.EDGES,a.PARTS
STRIPES=np.array([
    [-56,346,88954,5283459],
    [-55,7591,50783,5283682],
    [-54,7661,49887,5283633],
    [-53,8049,47755,5281022],
    [-52,7693,47939,5207654],
    [-51,7867,47848,5207847],
    [-50,8114,47772,5207733],
    [-49,8531,47769,5207864],
    [-48,8728,47760,5324374],
    [-47,8675,48097,5323553],
    [-46,9129,156158,5323532],
    [-45,9154,156108,5324083],
    [-44,9548,156123,5323336],
    [-43,9446,156058,5324092],
    [-42,9578,42440,5324081],
    [-41,9618,40896,5324082],
    [-40,9866,40810,5224933],
    [-39,10180,40856,5224924],
    [-38,10423,40766,5224911],
    [-37,10304,40717,5324477],
    [-36,10712,40712,5324037],
    [-35,10486,29656,5323785],
    [-34,10805,29249,5240953],
    [-33,10649,29270,5241069],
    [-32,11012,29189,5241101],
    [-31,10872,29169,5241088],
    [-30,11698,29161,5324234],
    [-29,11547,29202,5324233],
    [-28,11755,122878,5316646],
    [-27,11154,122944,5323788],
    [-26,11537,122774,5316638],
    [-25,588,123334,5316581],
])
PINS={
    0:(4383091,'3fdf1e2c8349af644d61c14cea4f65291d3e7f8888170d738f0eee645b9f0a6c'),
    1:(4828416,'39b19c24dbde5763994b4b972a4c7b47385d1aec8b61e279a332076f7230a57c'),
    2:(5298174,'d037f8caa438e60e88495b20098f5bae23e98bc6797e4328c9e8183aed2a3df1'),
    3:(5761938,'dac94053ac2517c3067f051e220c7fa0018bff3a1feaf09084b0dab2f7730453'),
    4:(6023520,'881d32ae5c1cf8838967abb78218b8d804cceeedcf05cced0a788cdb5fafa9fe'),
    5:(6522076,'858a61761646efa1d52615a26ab1b57f7867c6179d186994993152c7a55fb3b1'),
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
    return f.RAW/f'casda_racs_low2_v02_{j}.csv'


def query(j):
    n=count(j)
    lo,hi=EDGES[j:j+2]
    sql=(f'SELECT {COLUMNS} FROM {TABLE} WHERE dec_corr >= {lo} AND dec_corr < {hi} '
         'AND total_flux >= 8 ORDER BY id')
    return dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=str(n+1),QUERY=sql)


def check(z,lo,hi,ref):
    if (list(z.columns)!=COLUMNS.split(',') or len(z)!=ref[:,1].sum()
            or not pd.api.types.is_integer_dtype(z.id) or np.any(np.diff(z.id)<=0)):
        raise ValueError('CSV projection, row count or ordering')
    if ((z.dec_corr<lo)|(z.dec_corr>=hi)|(z.ra<0.)|(z.ra>=360.)|(z.total_flux<8.)).any():
        raise ValueError('query limits')
    if not np.isfinite(z[['ra','dec_corr','total_flux','flag']].values).all():
        raise ValueError('critical field')
    if z.field_id.isna().any() or z.s_code.isna().any():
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
    z=pd.read_csv(p,encoding='latin1',dtype={'field_id':str,'s_code':str},
                  float_precision='round_trip')
    check(z,*EDGES[j:j+2],expected(j))
    return z,pin


def collect():
    z=pd.concat([read(j)[0] for j in PARTS],ignore_index=True)
    if len(z)!=293316 or not z.id.is_unique or z.id.min()!=29161 or z.id.max()!=5324477:
        raise ValueError('aggregate mismatch')
    return z


def acquire(j):
    p=path(j)
    if os.path.lexists(p):
        return read(j,p)[1]
    tmp=p.with_suffix('.csv.partial')
    if os.path.lexists(tmp):
        raise FileExistsError(f'preserved partial {tmp}')
    key='racs_low2_'+str(j)
    params=query(j)
    limit=cap(j)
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
        if opt.acquire and sum(cap(j) for j in parts if not path(j).exists())+f.spent()>f.LIMIT:
            raise ValueError('insufficient ledger headroom')
        for j in parts:
            pin=acquire(j) if opt.acquire else read(j)[1]
            print(j,count(j),pin,'ledger',f.spent(),flush=True)
        if parts==PARTS:
            t=collect()
            print('verified',len(t),t.id.min(),t.id.max(),flush=True)


if __name__=='__main__':
    main()
