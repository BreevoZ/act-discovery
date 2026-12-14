"""Z109. A size-limited CASDA projection for shapes of RACS-low2 Stokes I sources."""
import argparse
import fcntl
import os
import signal
import numpy as np
import pandas as pd
import requests
from . import racs_second as b

a,f=b.a,b.f
KEY=['field_id','psf_maj','psf_min']
BEAM=['psf_pa','nrow']
FIT=['id','maj_axis','min_axis','pa']
PARTS=[-1,*b.PARTS]
PINS={
    -1:(9254,'e559ee31cc1ed33216a670737ddee076cd9638c77222f66a079c43ee9310f836'),
    0:(650816,'7e28b7ca81eca5bbf2473179c9a2153caea17e449b90706058583319134bbee9'),
    1:(719157,'81cc22723d6addfdbc68bc371b5e10977cafa700a3ca9c60aaefdc74db3f3775'),
    2:(789613,'442d355ea53ab7d05436a3389ea112ba96da96d0a4d0d1240bd180ce0ddcc825'),
    3:(843237,'500a60dffd31a16f28c81f7a18636807ab159d37b1b8c71d7ff81a4f1b2e4cf3'),
    4:(895900,'54661cf3a671361ac089e146fda56ac199354290a4aa2b95fe09cbe09e6db19d'),
    5:(974096,'1c73ae1da1fa14b2a4c5b45d7964b582f783e094a1f98efcb46773a6f2d7cc79'),
}


def overlap():
    w=b.collect()
    w=w[(w.total_flux>=15.)&(w.total_flux<500.)].copy()
    if not w.id.is_unique or not np.isfinite(w[['psf_maj','psf_min']].values).all():
        raise ValueError('first projection')
    return w


def expected(j,w):
    if j not in PARTS:
        raise ValueError('unknown projection')
    if j==-1:
        return w.groupby(KEY,as_index=False,sort=True).size().rename(columns={'size':'nrow'})
    low,high=b.EDGES[j:j+2]
    return w.loc[(w.dec_corr>=low)&(w.dec_corr<high),'id'].sort_values().to_numpy()


def path(j):
    if j not in PARTS:
        raise ValueError('part')
    return f.RAW/('casda_racs_low2_v02_'+('beam' if j<0 else f'fit_{j}')+'.csv')


def cap(j,n):
    return 4096+(92 if j<0 else 35)*n


def query(j,n):
    low,high=(b.EDGES[0],b.EDGES[-1]) if j==-1 else b.EDGES[j:j+2]
    where=(f' FROM {b.TABLE} WHERE dec_corr >= {low} AND dec_corr < {high}'
           ' AND total_flux >= 15 AND total_flux < 500')
    if j==-1:
        group=','.join(KEY+['psf_pa'])
        sql='SELECT '+group+',COUNT(*) AS nrow'+where+' GROUP BY '+group+' ORDER BY '+group
    else:
        sql='SELECT '+','.join(FIT)+where+' ORDER BY id'
    return dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=str(n+1),QUERY=sql)


def check(j,z,ref):
    names=KEY+BEAM if j<0 else FIT
    if list(z.columns)!=names or len(z)!=len(ref):
        raise ValueError('incomplete projection or repeated PSF')
    for k in names:
        if k!='field_id' and (not pd.api.types.is_numeric_dtype(z[k]) or not np.isfinite(z[k]).all()):
            raise ValueError('nonfinite '+k)
    if j<0:
        if z.duplicated(KEY).any() or (z.psf_pa.abs()>360.).any():
            raise ValueError('ambiguous PSF angle')
        pd.testing.assert_frame_equal(z[KEY+['nrow']].sort_values(KEY).reset_index(drop=True),
                                      ref,check_exact=True)
    else:
        if not pd.api.types.is_integer_dtype(z.id) or not np.array_equal(z.id,ref):
            raise ValueError('low2 source identity or order')
        if (z.pa.abs()>360.).any() or (z.min_axis<=0.).any() or (z.maj_axis<z.min_axis).any():
            raise ValueError('invalid fitted shape')


def read(j,ref,p=None,record=False):
    p=path(j) if p is None else p
    if p.is_symlink() or not p.is_file() or p.stat().st_size>=cap(j,len(ref)):
        raise ValueError('projection file')
    pin=p.stat().st_size,f.sha(p)
    if ((j in PINS or not record) and pin!=PINS.get(j)):
        raise ValueError('unrecognized hash')
    w=pd.read_csv(p,encoding='latin1',float_precision='round_trip')
    check(j,w,ref)
    return w,pin


def collect():
    w=overlap()
    beam=read(-1,expected(-1,w))[0]
    plus=pd.concat([read(j,expected(j,w))[0] for j in b.PARTS],ignore_index=True)
    out=w.merge(plus,on='id',how='left',validate='1:1').merge(
            beam[KEY+['psf_pa']],on=KEY,how='left',validate='m:1')
    if out[FIT+['psf_pa']].isna().any().any() or not np.array_equal(out.id,w.id):
        raise ValueError('lost shape')
    return out

def acquire(j,ref,record=False):
    p=path(j)
    if os.path.lexists(p):
        return read(j,ref,p,record)[1]
    tmp=p.with_suffix('.csv.partial')
    if os.path.lexists(tmp):
        raise FileExistsError(f'preserved partial {tmp}')
    if j not in PINS and not record:
        raise ValueError('missing pin')
    key=f'racs_low2_shape_{j}'
    n=len(ref)
    limit=cap(j,n)
    params=query(j,n)
    url=requests.Request('GET',a.ENDPOINT,params=params).prepare().url
    f.append(key=key,bytes=limit,url=url)
    used=limit
    try:
        with requests.Session() as session:
            session.trust_env=False
            h={'Accept-Encoding':'identity','User-Agent':'act-discovery/1.0 (scientific replication)'}
            with session.get(a.ENDPOINT,params=params,headers=h,timeout=(15,85),stream=True,
                             allow_redirects=False) as res:
                size=a.stream(res,tmp,limit)
                used=max(res.raw.tell(),size)
    finally:
        f.append(key=key,bytes=used-limit,end=used)
    pin=read(j,ref,tmp,record)[1]
    if os.path.lexists(p):
        raise FileExistsError(p)
    os.replace(tmp,p)
    return pin


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--acquire',action='store_true')
    parser.add_argument('--record',action='store_true')
    parser.add_argument('--part',type=int,nargs='+',choices=PARTS)
    opt=parser.parse_args()
    if opt.record and not opt.acquire:
        raise ValueError('record only on acquisition')
    if opt.acquire and 'microsoft' in os.uname().release.lower():
        if not os.getenv('ACTX_GUARD_PID') or int(os.getenv('ACTX_RESERVE_MIB','0'))<128:
            raise ValueError('guard required')
    parts=PARTS if opt.part is None else sorted(set(opt.part))
    signal.signal(signal.SIGTERM,f.interrupt)
    w=overlap()
    refs={j:expected(j,w) for j in parts}
    with (f.RAW/'transfer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        charge=sum(cap(j,len(refs[j])) for j in parts if not path(j).exists())
        if opt.acquire and f.spent()+charge>f.LIMIT:
            raise ValueError('transfer budget')
        for j in parts:
            ref=refs[j]
            pin=acquire(j,ref,opt.record) if opt.acquire else read(j,ref)[1]
            print(j,len(ref),pin,'ledger',f.spent(),flush=True)
    if parts==PARTS and not opt.record:
        print('rejoined',len(collect()))


if __name__=='__main__':
    main()
