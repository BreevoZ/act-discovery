"""Z47. Two fixed radio inputs from NASA HEASARC with the project transfer ledger."""
import argparse
import fcntl
import gzip
import os
import signal
import requests
from . import fetch as f

SERVER='https://heasarc.gsfc.nasa.gov/FTP/heasarc/dbase/tdat_files/'
FILES={
    'sumss':(10401763,'"9eb7e3-5b081360d4606"','1abdea743c5b71435fdf280ab7bd71fff2f397e1a22c031ef9da4fcc9d7a9d57'),
    'nvss':(96545678,'"5c12b8e-5b08191b0e8ea"','56f919cf39b33bb9ecc84af7597f3aec13e5a9f58d9d366cddbe8b23dc8c51f9'),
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
            if total>1024*f.CHUNK:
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
    if not digest:
        raise ValueError('no checksum')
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
        with requests.get(url,headers=hdr,stream=True,allow_redirects=False,timeout=(20,90)) as resp:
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


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--acquire',action='store_true')
    opts=parser.parse_args()
    if opts.acquire and 'microsoft' in os.uname().release.lower():
        if (int(os.getenv('ACTX_RESERVE_MIB','0'))<192 or not os.getenv('ACTX_GUARD_PID')):
            raise ValueError('use the live guard with 192 MiB or more')
    f.RAW.mkdir(parents=True,exist_ok=True)
    signal.signal(signal.SIGTERM,f.interrupt)
    with (f.RAW/'transfer.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        for key in FILES:
            if opts.acquire:
                info=acquire(key)
            else:
                info=validate(path(key),key)
            print(key,info,'ledger',f.spent(),flush=True)


if __name__=='__main__':
    main()
