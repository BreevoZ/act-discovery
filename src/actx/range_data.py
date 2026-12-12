"""Download exact FITS byte ranges with a common source identity and the shared reservation cap."""
import argparse
import fcntl
import json
import os
import signal
import requests
from .fetch import RAW,DATA,CHUNK,spent,LIMIT,append,sha,now,interrupt

RECORDS=json.loads((DATA/'ranges.json').read_text())
MANIFEST=DATA/'range_checksums.json'


def local(key):
    return RAW/RECORDS[key]['filename']


def validate(spec,done,status,headers):
    lo=spec['start']+done
    hi=spec['start']+spec['bytes']-1
    if (status!=206 or headers.get('Content-Range')!=f"bytes {lo}-{hi}/{spec['total']}" or
        int(headers.get('Content-Length',-1))!=hi+1-lo or headers.get('ETag')!=spec['etag'] or
        headers.get('Content-Encoding','identity')!='identity'):
        raise ValueError('Expected the exact uncompressed byte range of the specified source version')


def fetch(key,record=False):
    spec=RECORDS[key]
    url=spec['url']
    file=local(key)
    old=json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
    if key not in old and not record:
        raise ValueError('First use requires --record')
    if key in old and any(old[key][k]!=v for k,v in spec.items()):
        raise ValueError('Changed request or source')
    n=spec['bytes']
    if file.exists():
        if file.stat().st_size!=n or sha(file)!=old[key]['sha256']:
            raise ValueError('Unexpected local data')
        print(key,'verified',n,flush=True)
        return
    partial=file.with_name(file.name+'.partial')
    pos=partial.stat().st_size if partial.exists() else 0
    if pos>n or spent()+n-pos>LIMIT:
        raise ValueError('Bad partial file or insufficient budget')
    if pos<n:
        first=spec['start']+pos
        final=spec['start']+n-1
        headers={'Accept-Encoding':'identity','Range':f'bytes={first}-{final}',
                 'If-Match':spec['etag'],'User-Agent':'act-discovery/1.0 (scientific replication)'}
        print(now(),key,first,final,flush=True)
        with requests.get(url,stream=True,headers=headers,timeout=(30,120)) as response:
            response.raise_for_status()
            validate(spec,pos,response.status_code,response.headers)
            append(key=key,bytes=n-pos,url=url,etag=spec['etag'],range_start=first,range_end=final)
            try:
                with partial.open('ab') as f:
                    for chunk in response.iter_content(CHUNK):
                        pos+=len(chunk)
                        if pos>n:
                            raise ValueError('Oversize range')
                        f.write(chunk)
                        if pos%(128*CHUNK)==0:
                            print(key,pos,flush=True)
                    f.flush()
                    os.fsync(f.fileno())
            finally:
                append(key=key,bytes=pos-n,end=pos)
    if partial.stat().st_size!=n:
        raise ValueError('Short range')
    digest=sha(partial)
    if key in old:
        if digest!=old[key]['sha256']:
            raise ValueError('Range checksum failure')
    else:
        old[key]=dict(**spec,sha256=digest,first_utc=now())
        writing=MANIFEST.with_suffix('.tmp')
        writing.write_text(json.dumps(old,sort_keys=True,indent=2)+'\n')
        writing.replace(MANIFEST)
    partial.replace(file)
    print(key,digest,'spent',spent(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('keys',nargs='+',choices=sorted(RECORDS))
    p.add_argument('--record',action='store_true')
    a=p.parse_args()
    RAW.mkdir(parents=True,exist_ok=True)
    signal.signal(signal.SIGTERM,interrupt)
    with (RAW/'transfer.lock').open('a') as r:
        fcntl.flock(r,fcntl.LOCK_EX)
        for k in a.keys:
            fetch(k,a.record)

