"""Z45. Verify the archived eRASS1 subset against the published table row by row."""
import json
import gzip
import numpy as np
from . import points
from .fetch import DATA,raw,sha
from .compact import signature

EXPECTED='6411dcc45a79aa5e542b61b938b93d15f5913a17501676293b3e1cbc23640453'
KEY='pointsrc'
COLUMNS=('ra','dec','source_extent','b0_detect_likelihood','b1_counts','ra_raw','dec_raw')
META=json.loads((DATA/'ancillary_checksums.json').read_text())[KEY]


def subset():
    with np.load(points.PATH,allow_pickle=False) as z:
        values=np.column_stack([z[k] for k in COLUMNS])
    if values.shape!=(930203,len(COLUMNS)) or not np.isfinite(values).all():
        raise ValueError('eRASS1 rows')
    if signature(values)!=EXPECTED:
        raise ValueError('verified positions or photometry changed')
    return values


def compare(values,rows):
    keys=[]
    for line in rows:
        if line.strip()==b'<DATA>':
            break
        if line.startswith(b'field['):
            keys.append(line.split(b']',1)[0][6:].decode('ascii'))
    if len(keys)!=250 or len(set(keys))!=250:
        raise ValueError('field metadata')
    idx=[keys.index(k) for k in COLUMNS]
    end=max(idx)+1
    pending=[]
    count=0
    def flush():
        nonlocal count
        if len(pending):
            np.testing.assert_array_equal(values[count:count+len(pending)],np.asarray(pending,float))
            count+=len(pending)
            pending.clear()
    for line in rows:
        if line.strip().startswith((b'<END>',b'</DATA>')):
            break
        t=line.split(b'|',end)
        if not t[0].strip():
            continue
        pending.append([t[k] for k in idx])
        if len(pending)==8192:
            flush()
    flush()
    if count!=len(values):
        raise ValueError('row count')
    return count


def run():
    if raw(KEY).stat().st_size!=META['bytes'] or sha(raw(KEY))!=META['sha256']:
        raise ValueError('raw catalog checksum')
    values=subset()
    with gzip.open(raw(KEY),'rb') as f:
        n=compare(values,f)
    print('verified',n,'rows',len(COLUMNS),'columns',signature(values),flush=True)


if __name__=='__main__':
    run()
