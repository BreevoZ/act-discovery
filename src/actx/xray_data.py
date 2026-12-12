"""Read only a bounded gzip prefix sufficient for the primary image.

The DR1 files include many binary table extensions after the image. We need
only the primary HDU through the last target cutout. Record the exact byte
range, upstream full size and SHA-256 of the consumed prefix. No scripts from
the data archive are used.
"""
import argparse
import fcntl
import json
from pathlib import Path
import re
import signal
import time
import warnings
import zlib
import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS,FITSFixedWarning
from .fetch import DATA,RAW,spent,append,sha,now,LIMIT,interrupt
from .measure import read_sample
from .tiles import BASE

PARTS=RAW/'erass_images'
MANIFEST=DATA/'xray_images.json'
CHUNK=2**18
SAFETY=60*2**20


def url_for(tile,kind):
    assert re.fullmatch('e[mb]01_[0-9]{6}',tile)
    folder={'Image':'EXP_010','ExposureMap':'DET_010'}[kind]
    return f'{BASE}/{tile[-3:]}/{tile[5:8]}/{folder}/{tile}_024_{kind}_c010.fits.gz'


def prefix(tile,kind):
    return PARTS/f'{tile}_{kind}.gzpart'


def read_header(data):
    if len(data)<2880:
        return None
    for end in range(0,min(len(data),2880*40),80):
        if data[end:end+8]==b'END     ':
            offset=(end//2880+1)*2880
            h=fits.Header.fromstring(bytes(data[:offset]).decode('ascii'),sep='')
            if h['NAXIS']!=2 or h['NAXIS1']>4000 or h['NAXIS2']>4000:
                raise ValueError('Unexpected image geometry')
            return h,offset
    return None


def wcs(header):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        return WCS(header,fix=False,naxis=2)


def need(h,start,a):
    pix=abs(h['CDELT2'])*60.
    _,yc=wcs(h).world_to_pixel_values(a.RA_XFIT.values,a.DEC_XFIT.values)
    max_y=(yc+(3*a.theta.values+2.5)/pix).max()
    rows=min(h['NAXIS2'],int(np.ceil(max_y))+4)
    stride=h['NAXIS1']*abs(h['BITPIX'])//8
    assert 0<rows*stride<SAFETY
    return rows,start+rows*stride


def read(tile,kind,a):
    data=zlib.decompressobj(31).decompress(prefix(tile,kind).read_bytes(),SAFETY)
    h,start=read_header(data)
    rows,end=need(h,start,a)
    if len(data)<end:
        raise IOError('Short prefix')
    dtype={-32:'>f4',-64:'>f8',32:'>i4',16:'>i2',8:'>u1'}[h['BITPIX']]
    im=np.frombuffer(data,dtype=dtype,offset=start,count=rows*h['NAXIS1']).reshape(rows,-1)
    if h.get('BSCALE',1)!=1 or h.get('BZERO',0)!=0:
        im=im*h.get('BSCALE',1)+h.get('BZERO',0)
    return im,h


def get_part(session,url,path,offset,last):
    if spent()+last+1-offset>LIMIT:
        raise RuntimeError('Public download limit reached')
    headers={'Accept-Encoding':'identity','Range':f'bytes={offset}-{last}'}
    with session.get(url,headers=headers,stream=True,timeout=(12,90)) as response:
        response.raise_for_status()
        if response.status_code!=206 or response.headers.get('Content-Encoding','identity')!='identity':
            raise ValueError('Expected a literal byte range')
        lo,hi,size=map(int,re.fullmatch('bytes ([0-9]+)-([0-9]+)/([0-9]+)',response.headers['Content-Range']).groups())
        if lo!=offset or hi!=min(last,size-1):
            raise ValueError('Bad byte range')
        expected=hi-lo+1
        append(key=path.name,bytes=expected,offset=offset,url=url)
        actual=0
        try:
            with path.open('ab') as stream:
                for b in response.iter_content(CHUNK):
                    actual+=len(b)
                    stream.write(b)
        finally:
            if expected!=actual:
                append(key=path.name,bytes=actual-expected,end=offset+actual)
        return size


def one(session,tile,kind,a,known,alternate=False):
    path=prefix(tile,kind)
    # Some boundary images have eb01 names despite em01 in the cluster ID.
    alt=('eb01' if tile.startswith('em01') else 'em01')+tile[4:]
    url=url_for(alt if alternate else tile,kind)
    if known and known['url']==url_for(alt,kind):
        url=known['url']
    if known and known['url']!=url:
        raise ValueError('Unexpected source')
    have=path.stat().st_size if path.exists() else 0
    target=known['bytes'] if known else 0
    if known:
        if have<target:
            get_part(session,url,path,have,target-1)
        if path.stat().st_size!=target or sha(path)!=known['sha256']:
            raise ValueError('Checksum mismatch')
        return known
    size=None
    decoder=zlib.decompressobj(31)
    data=bytearray()
    if have:
        data.extend(decoder.decompress(path.read_bytes(),SAFETY))
    while True:
        result=read_header(data)
        if result:
            h,start=result
            rows,end=need(h,start,a)
            if len(data)>=end:
                break
            if size and have>=size:
                raise IOError('Upstream file incomplete')
            if len(data)>=SAFETY:
                raise ValueError('Image exceeds safety limit')
        step=CHUNK if kind=='Image' else 2**21
        # Estimate remaining compressed length from the bytes already decoded.
        if result and have:
            approx=int(np.ceil(have*((end/len(data))-1)*1.06/step))*step
            step=max(step,min(approx,16*2**20))
        size=get_part(session,url,path,have,have+step-1)
        with path.open('rb') as f:
            f.seek(have)
            data.extend(decoder.decompress(f.read(),SAFETY-len(data)))
            have=f.tell()
    if size is None:
        reply=session.head(url,timeout=20)
        reply.raise_for_status()
        size=int(reply.headers['Content-Length'])
    return dict(bytes=have,rows=rows,full_size=size,sha256=sha(path),url=url,first_utc=now())


def acquire(kind,record,limit=None,first=0):
    df=read_sample()
    PARTS.mkdir(exist_ok=True)
    groups=list(df.groupby(df.DETUID.str[:11]))
    selected=groups[first:first+limit] if limit else groups[first:]
    with (RAW/'images.lock').open('a') as lock,requests.Session() as session:
        fcntl.flock(lock,fcntl.LOCK_EX)
        session.headers['User-Agent']='act-discovery/1.0 (scientific replication)'
        manifest=json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
        for j,(tile,a) in enumerate(selected,first):
            key=prefix(tile,kind).name
            info=manifest.get(key)
            if not info and not record:
                raise ValueError(f'Missing hash for {tile} {kind}')
            alternate=False
            for trial in range(5):
                try:
                    result=one(session,tile,kind,a,info,alternate)
                    break
                except requests.RequestException as exc:
                    if (not info and not alternate and exc.response is not None
                            and exc.response.status_code==404 and trial<4):
                        alternate=True
                        print(now(),key,'Testing boundary-tile filename',flush=True)
                        continue
                    if trial==4:
                        raise
                    print(now(),key,'Retry',exc,flush=True)
                    time.sleep(2**trial)
            if not info:
                manifest[key]=result
                temp=MANIFEST.with_suffix('.tmp')
                temp.write_text(json.dumps(manifest,indent=1,sort_keys=True)+'\n')
                temp.replace(MANIFEST)
            if j%25==0 or j==first+len(selected)-1:
                print(now(),kind,j+1,'/',len(groups),'last',key,'bytes',result['bytes'],'budget',spent(),flush=True)


if __name__=='__main__':
    signal.signal(signal.SIGTERM,interrupt)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('kind',choices=['Image','ExposureMap'])
    p.add_argument('--record',action='store_true')
    p.add_argument('--limit',type=int)
    p.add_argument('--first',type=int,default=0)
    args=p.parse_args()
    acquire(args.kind,args.record,args.limit,args.first)
