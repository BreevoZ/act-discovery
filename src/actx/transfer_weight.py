"""The fractional weight transferred in the Z6 groups, computed without sky amplitudes."""
import gzip
import json
import tarfile
from time import monotonic
from pathlib import Path
import numpy as np
import pandas as pd
from . import random_lensing as rl
from .compact import signature, write_npz
from .fetch import raw,DATA

OUT = rl.vd.OUT
BASE = rl.vd.FOLDER/'compact'/'transfer'
MEASURES = ['count','gain','energy','active','singleton','completeness','high','groups']


def mask_only():
    """Check ACT archive, hash the one required member, and release FITS bytes."""
    src = raw('lensing')
    if rl.maps.sha(src)!=json.loads((DATA/'checksums.json').read_text())['lensing']['sha256']:
        raise ValueError('ACT archive checksum')
    name = rl.maps.member('baseline','mask')
    meta = json.loads(rl.maps.MANIFEST.read_text())[name]
    with gzip.open(src,'rb') as stream, tarfile.open(fileobj=stream,mode='r|',bufsize=2**20) as arc:
        for m in arc:
            if m.name.removeprefix('./')==name:
                with rl.maps.read_verified(arc,m,meta) as bio:
                    return {('mv','mask'):rl.maps.decode(bio,'mask')}
    raise ValueError('ACT mask absent')


def leverage(a):
    if not len(a):
        return np.empty((0,3),np.int64),np.empty((0,len(MEASURES)))
    v,n,active,h = rl.lr.strata(a)
    m = v-1.
    keys,g = np.unique(a[rl.KEYS].to_numpy(np.int64),axis=0,return_inverse=True)
    one = (n==1)
    arrays = [np.ones(len(a)),np.maximum(m,0.),m*m,active,one,a.C.values,a.C.values>1.,1./n]
    vals = np.stack([np.bincount(g,u) for u in arrays],axis=1)
    np.testing.assert_allclose(vals[:,1],.5*np.bincount(g,np.abs(m)),atol=1.e-8)
    np.testing.assert_allclose(vals[:,-1],np.round(vals[:,-1]),atol=1.e-8,rtol=1.e-10)
    if (m[one]!=0).any() or (vals[:,1]>vals[:,0]).any():
        raise ValueError('invalid gain')
    return keys,vals


def run():
    manifest = pd.read_csv(OUT/'random_lensing_manifest.csv')
    start = monotonic()
    key = rl.signature_key()
    sky = {}
    rows = []
    for tag in ('elg','lrg'):
        for cap in rl.CAPS:
            d = rl.sample(tag,cap)
            sub = manifest[(manifest.tag==tag)&(manifest.cap==cap)]
            spec = signature(Path(__file__),key,tag,cap,sub.key.tolist())
            target = BASE/f'{tag}_{cap}.npz'
            build = not target.exists()
            meta = []
            for j,batch in enumerate(rl.batches(d)):
                ident = signature(key,tag,cap,j,*[batch[k].values for k in batch])
                data = sub[sub.batch==j]
                if set(data.footprint)!=set(rl.FOOT) or not (data.key==ident).all():
                    raise ValueError('Z6 inputs changed')
                if not build:
                    continue
                for i,foot in enumerate(rl.FOOT):
                    expected = data[data.footprint==foot].iloc[0]
                    if expected.kept<=0:
                        continue
                    if foot=='act' and 'act' not in sky:
                        print('reading verified mask',flush=True)
                        sky['act']=mask_only()
                    a,w,_ = rl.sightlines(batch,foot,sky)
                    k,v = leverage(a.loc[w[:,0]>0])
                    if len(k)!=expected.groups or v[:,0].sum()!=expected.kept:
                        raise ValueError('mask disagreement')
                    meta.append(np.column_stack([np.full(len(k),i),k,v]))
            if build:
                write_npz(target,ident=spec,data=np.vstack(meta))
            with np.load(target,allow_pickle=False) as z:
                if str(z['ident'])!=spec:
                    raise ValueError('stale transfer file')
                frame=pd.DataFrame(z['data'],columns=['foot']+rl.KEYS+MEASURES)
                if not np.isfinite(frame.values).all() or frame.duplicated(['foot']+rl.KEYS).any():
                    raise ValueError('invalid transfer file')
            frame['footprint'] = np.array(rl.FOOT)[frame.foot.astype(int)]
            for k in rl.KEYS:
                frame[k] = frame[k].astype(int)
            rows.append(frame.assign(tag=tag,cap=cap))
            print(tag,cap,len(frame),round(monotonic()-start,2),flush=True)
            del d
    table = pd.concat(rows,ignore_index=True)
    return manifest,table.drop(columns='foot')


def combine(data,table,foot):
    """Join on every original count subgroup, never on catalog order alone."""
    keys = ['cap','tag']+rl.KEYS
    t = table[table.footprint==foot].drop(columns='footprint')
    d = data[(data.tag!='random')&(data.scheme=='exact')][keys+['n']]
    joined = d.merge(t,on=keys,how='outer',validate='one_to_one')
    if not (joined.n==joined['count']).all():
        raise ValueError('Z6 coverage mismatch')
    # New columns are *sums* in the same convention as the sky response.
    a = data.merge(t,on=keys,how='left',validate='many_to_one')
    a.loc[a.tag=='random',MEASURES]=0.
    if a[MEASURES].isna().any().any():
        raise ValueError('unaligned cells')
    return a
