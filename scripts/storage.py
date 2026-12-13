"""Storage snapshot for this WSL host. Run inside scripts/guarded.py."""
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
import argparse
import json
import os
import stat

HOST=Path('/mnt/c/Users/31000/wsl-recovery')
ARCHIVE=Path('/mnt/d/ACT-archive/ACT-cold-455773d-20261212')


def bucket(p):
    name=p.as_posix()
    if name.startswith('data/derived/velocity/compact'):
        return 'compact'
    if name.startswith('data/derived/velocity'):
        return 'velocity'
    if name.startswith('.local/replay'):
        return 'replays'
    if name.startswith('data/derived/'):
        return 'derived_other'
    if name.startswith('data/raw/'):
        return 'raw'
    if name.startswith('.local/'):
        return p.parts[1] if len(p.parts)>1 and p.parts[1] in (
            'native','home','envs','pkgs','wheels','tmp','cache','cuda-cache','mpl','disk') else 'local_other'
    if p.parts[0] in ('.git','results','figures','reports','.pytest_cache'):
        return p.parts[0]
    return 'other'


def disk_tree(root):
    """Count allocated blocks once even for hard links. No symlink traversal."""
    seen=set()
    totals=Counter()
    summary=Counter()
    todo=[Path('.')]
    while todo:
        p=todo.pop()
        s=(root/p).lstat()
        k=(s.st_dev,s.st_ino)
        if k in seen:
            summary['multiply_linked_references']+=1
            continue
        seen.add(k)
        totals[bucket(p) if p.parts else 'other']+=s.st_blocks*512
        if stat.S_ISDIR(s.st_mode):
            with os.scandir(root/p) as it:
                todo.extend(p/a.name for a in sorted(it,key=lambda e:e.name,reverse=True))
        elif stat.S_ISLNK(s.st_mode):
            summary['symlinks']+=1
        elif stat.S_ISREG(s.st_mode):
            summary['files']+=1
            summary['logical_regular_bytes']+=s.st_size
            if p.suffix in ('.partial','.tmp'):
                summary['partial_tmp_allocated']+=s.st_blocks*512
            if p.suffix=='.gzpart':
                summary['intentional_gzpart_bytes']+=s.st_size
    return dict(allocated=dict(sorted(totals.items())),bytes=sum(totals.values()),details=dict(summary))


def snapshot(g):
    host=g.read_host()
    before=g.guard().probe()
    if before is None or min(host[0],before)<80*g.GiB or host[1]<8*g.GiB:
        raise RuntimeError('Insufficient host space or no measurement')
    row=disk_tree(g.ROOT)
    row.update(utc=datetime.now(timezone.utc).isoformat(timespec='seconds'),
               ledger=sum(int(json.loads(s)['bytes']) for s in
                          (g.ROOT/'data/raw/ledger.jsonl').read_text().splitlines()),
               archive_D=sum(p.lstat().st_size for p in ARCHIVE.rglob('*')
                             if stat.S_ISREG(p.lstat().st_mode)),
               recovery_C=sum((HOST/'backup'/p).stat().st_size for p in ('core.tar','sessions.tar')),
               vhdx_length=g.VHDX.stat().st_size)
    row['D_free'],row['C_free']=g.read_host()
    return row


if __name__=='__main__':
    # Isolated stdlib interpreter. No user site or external imports.
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    import guarded
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--record',action='store_true')
    args=cli.parse_args()
    data=snapshot(guarded)
    line=json.dumps(data,sort_keys=True)
    if args.record:
        p=guarded.BASE/'space.jsonl'
        with os.fdopen(os.open(p,os.O_APPEND|os.O_CREAT|os.O_WRONLY|os.O_NOFOLLOW,0o600),'a') as f:
            f.write(line+'\n')
    print(line)
