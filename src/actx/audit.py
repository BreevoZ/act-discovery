"""Reconcile local raw content with its immutable manifests and optional download ledger."""
import argparse
import json
from collections import Counter
from .fetch import DATA,RAW,LEDGER,LIMIT,raw,sha,SOURCES

MANIFESTS=['checksums','ancillary_checksums','tile_checksums','xray_images','range_checksums']


def inventory():
    entries={}
    for name in MANIFESTS:
        for k,entry in json.loads((DATA/(name+'.json')).read_text()).items():
            if k in entries:
                raise ValueError('Overlapping key '+k)
            if name=='xray_images':
                path=RAW/'erass_images'/k
            elif name=='range_checksums':
                path=RAW/entry['filename']
            else:
                if SOURCES[k]!=[entry['bytes'],entry['url']]:
                    raise ValueError('Metadata drift '+k)
                path=raw(k)
            if not path.is_relative_to(RAW) or '..' in path.parts:
                raise ValueError('Bad raw path')
            entries[k]=(name,path,entry)
    if len({t[1] for t in entries.values()})!=len(entries):
        raise ValueError('Duplicate path')
    return entries


def audit(ledger=True,hashes=True):
    files=inventory()
    by_key=Counter()
    lines=[]
    if ledger:
        lines=[json.loads(l) for l in LEDGER.read_text().splitlines()]
        for record in lines:
            by_key[record['key']]+=record['bytes']
        if set(by_key)!=set(files) or by_key.total()>LIMIT:
            raise ValueError('Ledger differs from the file inventory or exceeds budget')
    groups={}
    surplus={}
    for k,(name,path,item) in files.items():
        size=path.stat().st_size
        if size!=item['bytes'] or (hashes and sha(path)!=item['sha256']):
            raise ValueError('Content mismatch '+k)
        g=groups.setdefault(name,dict(entries=0,content_bytes=0))
        g['entries']+=1
        g['content_bytes']+=size
        if ledger:
            g['ledger_bytes']=g.get('ledger_bytes',0)+by_key[k]
            if by_key[k]<size:
                raise ValueError('Under-counted '+k)
            if by_key[k]>size:
                surplus[k]=by_key[k]-size
    out=dict(distinct_bytes=sum(t['content_bytes'] for t in groups.values()),groups=groups,
             limit_download_manager=LIMIT)
    if ledger:
        out.update(first=lines[0]['utc'],latest=lines[-1]['utc'],ledger_bytes=by_key.total(),
                   surplus_reservations=surplus)
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--no-ledger',action='store_true',help='Check file integrity in a local copy.')
    p.add_argument('--sizes-only',action='store_true',help='Skip expensive content hashing.')
    p.add_argument('--record',action='store_true',help='Record totals of this acquisition in data/acquisition.json.')
    args=p.parse_args()
    if args.record and (args.no_ledger or args.sizes_only):
        p.error('--record requires the full audit')
    result=json.dumps(audit(not args.no_ledger,not args.sizes_only),indent=2,sort_keys=True)
    print(result)
    if args.record:
        (DATA/'acquisition.json').write_text(result+'\n')

