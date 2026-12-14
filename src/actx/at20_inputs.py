"""Z104. Versioned high-frequency data files from NASA HEASARC."""
import argparse
import fcntl
import gzip
import os
import io
import numpy as np
import pandas as pd
from .compact import write_csv
import signal
import requests
from . import fetch as f

SERVER='https://heasarc.gsfc.nasa.gov/FTP/heasarc/dbase/tdat_files/'
FILES={
    'at20g':(267507,'"414f3-5b081e1f4de1a"','ad926cd457bb0790e29ae1e1b75beb8cefbfd5fae1a0c84383fb3e03d58c0205'),
    'at20gharc':(288961,'"468c1-5b081e1e0bdcd"','9675ce39225d71bda15f8f2e9781bb28b6e74192bb2f63b04900846e3ee4f252'),
}


def path(key):
    if key not in FILES:
        raise ValueError('catalog')
    return f.RAW/f'heasarc_{key}.tdat.gz'


def validate(p,key):
    n,etag,digest=FILES[key]
    if p.is_symlink() or not p.is_file() or p.stat().st_size!=n:
        raise ValueError('missing or wrong size')
    found=f.sha(p)
    if found!=digest:
        raise ValueError('unverified radio input')
    with gzip.open(p,'rb') as temp:
        # Bound decompression and read through the CRC with no text dump.
        total=0
        while chunk:=temp.read(f.CHUNK):
            total+=len(chunk)
            if total>8*f.CHUNK:
                raise ValueError('expanded size')
    return found,total


def check_headers(response,offset,n,etag):
    response.raise_for_status()
    h=response.headers
    if (response.status_code!=(206 if offset else 200) or
          h.get('ETag')!=etag or int(h.get('Content-Length',-1))!=n-offset or
          h.get('Content-Encoding','identity')!='identity' or 'Transfer-Encoding' in h):
        raise ValueError('unexpected response for version-pinned catalog')
    if offset and h.get('Content-Range')!=f'bytes {offset}-{n-1}/{n}':
        raise ValueError('range')


def acquire(key):
    dest=path(key)
    if os.path.lexists(dest):
        return validate(dest,key)
    n,etag,digest=FILES[key]
    tmp=dest.with_suffix('.gz.partial')
    if tmp.is_symlink() or (tmp.exists() and (not tmp.is_file() or tmp.stat().st_nlink!=1)):
        raise ValueError('unsafe working file')
    offset=tmp.stat().st_size if tmp.exists() else 0
    if offset>n or f.spent()+n-offset>f.LIMIT:
        raise ValueError('file size or budget')
    if offset<n:
        url=SERVER+dest.name
        hdr={'User-Agent':'act-discovery/1.0 (scientific replication)',
             'Accept-Encoding':'identity','If-Match':etag}
        if offset:
            hdr['Range']=f'bytes={offset}-'
        with requests.Session() as session:
            session.trust_env=False
            with session.get(url,headers=hdr,stream=True,allow_redirects=False,timeout=(20,90)) as resp:
                check_headers(resp,offset,n,etag)
                f.append(key=key,bytes=n-offset,etag=etag,url=url,offset=offset)
                size=offset
                try:
                    with tmp.open('ab' if offset else 'xb') as buf:
                        for data in resp.iter_content(f.CHUNK):
                            size+=len(data)
                            if size>n:
                                raise ValueError('size')
                            buf.write(data)
                        buf.flush()
                        os.fsync(buf.fileno())
                finally:
                    # If killed outright, the conservative prior charge remains.
                    obtained=max(size-offset,resp.raw.tell())
                    f.append(key=key,bytes=obtained+offset-n,end=obtained+offset)
    result=validate(tmp,key)
    if os.path.lexists(dest):
        raise FileExistsError(dest)
    os.replace(tmp,dest)
    return result


def read(key):
    p=path(key)
    digest,size=validate(p,key)
    with gzip.open(p,'rb') as stream:
        raw=stream.read(size+1)
    if len(raw)!=size:
        raise ValueError('size')
    lines=raw.splitlines()
    first=lines.index(b'<DATA>')
    keys=next(row for row in lines[:first] if row.startswith(b'line[1] =')).decode().split('=')[1].split()
    rows=lines[first+1:lines.index(b'<END>')]
    if len(set(keys))!=len(keys) or any(row.count(b'|')!=len(keys) or row[-1:]!=b'|' for row in rows):
        raise ValueError('layout')
    data=b'\n'.join(row[:-1] for row in rows)
    return pd.read_csv(io.BytesIO(data),sep='|',names=keys,float_precision='round_trip')



def visibility(v):
    """Use exact integer comparisons at the tabulated precision. Retain signed values."""
    valid=np.isfinite(v)
    n=valid.sum(axis=1)
    cent=np.rint(np.where(valid,v,0.)*100.)
    if (np.isinf(v).any() or (valid[:,1:]&~valid[:,:-1]).any() or (np.diff(v,axis=1)<0.).any()
            or not np.allclose((100.*v)[valid],cent[valid],rtol=0.,atol=1.e-9)):
        raise ValueError('visibility precision, order or gap')
    cent=cent.astype(int)
    def divide(a):
        return np.divide(a,n,out=np.full(len(n),np.nan),where=n>0)
    return dict(nvis=n,vmean=divide(cent.sum(axis=1))*.01,
                compact=(n>0)&(cent.sum(axis=1)>=86*n),minimum=cent[:,0]>=86,
                any_compact=np.any(cent>=86,axis=1),fraction=divide((cent>=86).sum(axis=1)))


def named_coords(names):
    """Integer truncation boxes in the main source identifiers."""
    h=names.str.extract(r'^AT20G J(\d\d)(\d\d)(\d\d)-(\d\d)(\d\d)(\d\d)$')
    if h.isna().any().any():
        raise ValueError('identifier')
    hr,mi,sec,de,dm,ds=h.to_numpy(dtype=int).T
    return (hr*3600+mi*60+sec)/240.,-(de*3600+dm*60+ds)/3600.


def collect():
    a=read('at20g')
    b=read('at20gharc')
    z=a.merge(b,on='name',suffixes=['','_2'],validate='one_to_one',how='inner',sort=False)
    if a.shape!=(5890,32) or b.shape!=(5890,26) or len(z)!=len(a):
        raise ValueError('catalog shape or name disagreement')
    jra,jdec=named_coords(z.name)
    z['name_ra_delta']=(z.ra-jra)*3600.
    z['name_dec_delta']=(jdec-z.dec)*3600.
    if (not z.name_ra_delta.between(-.0001,15.).all() or
            not z.name_dec_delta.between(-.0001,1.).all() or not z.ra.eq(z.ra_2).all()):
        raise ValueError('main position or RA disagreement')
    z['coordinate_conflict']=z.dec.ne(z.dec_2)
    q=z[z.coordinate_conflict]
    if set(q.name)!={'AT20G J195345-413800','AT20G J222918-405132'}:
        raise ValueError('unexpected position disagreement')
    np.testing.assert_allclose(q.dec_2,q.ra/15.,rtol=0.,atol=1.e-8)
    z['main_flux_blank']=z.flux_1p5_cm.isna()
    h=z.main_flux_blank
    if (h.sum()!=11 or not (z.loc[h,'source_flags']=='e').all() or
            not z.flux_1p5_cm[~h].eq(z.flux_20_ghz[~h]).all() or not (z.flux_20_ghz>=40.).all()):
        raise ValueError('20 GHz flux comparison')
    v=z[['vis_'+str(i) for i in range(1,9)]].values
    z=z.assign(**visibility(v))
    missing=z.nvis==0
    if (not np.array_equal(missing,z.source_flags_2.str.contains('n',na=False)) or
            not np.array_equal(missing,z.vis_error.isna()) or
            (missing.sum(),z.minimum.sum(),z.compact.sum())!=(351,4259,4419)):
        raise ValueError('unexpected visibility counts')
    return z


def audit(z):
    counts=[]
    for key in FILES:
        digest,expanded=validate(path(key),key)
        counts.append(dict(catalog=key,compressed=FILES[key][0],expanded=expanded,sha256=digest,
            sources=len(z),positions_differ=z.coordinate_conflict.sum(),blank_main_flux=z.main_flux_blank.sum(),
            quality_g=(z.quality_flag=='g').sum(),visibility_sources=(z.nvis>0).sum(),
            visibilities=z.nvis.sum(),sources_negative=(z.vis_1<0.).sum(),
            negatives=(z[['vis_'+str(i) for i in range(1,9)]]<0.).sum().sum(),mean_above_one=(z.vmean>1.).sum(),
            minimum=z.minimum.sum(),source_mean=z.compact.sum(),any_high=z.any_compact.sum()))
    fields=['name','ra','dec','dec_2','name_ra_delta','name_dec_delta','coordinate_conflict',
            'main_flux_blank','source_flags','flux_1p5_cm','flux_20_ghz','nvis','vmean','minimum','compact']
    discrepant=z.loc[z.coordinate_conflict|z.main_flux_blank,fields]
    write_csv(f.ROOT/'results/at20_inputs_audit.csv',pd.DataFrame(counts))
    write_csv(f.ROOT/'results/at20_inputs_flags.csv',discrepant)
    print('joined',len(z),'flagged',len(discrepant),'measured',(z.nvis>0).sum(),
          'compact',z.compact.sum(),'minimum',z.minimum.sum())


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--acquire',action='store_true')
    opts=parser.parse_args()
    if opts.acquire and 'microsoft' in os.uname().release.lower():
        if (int(os.getenv('ACTX_RESERVE_MIB','0'))<192 or not os.getenv('ACTX_GUARD_PID')):
            raise ValueError('use the live guard with 192 MiB or more')
    assert f.RAW.is_dir()
    signal.signal(signal.SIGTERM,f.interrupt)
    with (f.RAW/'transfer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        for key in FILES:
            if opts.acquire:
                info=acquire(key)
            else:
                info=validate(path(key),key)
            print(key,info,'ledger',f.spent(),flush=True)
    audit(collect())


if __name__=='__main__':
    main()
