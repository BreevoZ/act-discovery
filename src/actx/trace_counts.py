"""V3. Counts in angular annuli and spectroscopic windows around the R2 centers."""
import argparse
from time import monotonic
import numpy as np
from .initial_pairs import table
from .lrg_catalog import Sky,coverage,atomic,DERIVED

EDGES=np.array([.2,1.5,3.,5.,8.,15.,22.,30.,45.,60.])
CUTS=np.array([.005,.01,.025,.05,.08])
FOLDER=DERIVED/'trace'
BATCH=6000


def coords(a,kind='best'):
    ref=a.z.values
    if kind=='best':
        ref=np.where(np.isfinite(a.ref.values),a.ref.values,ref)
    elif kind!='wh':
        raise ValueError('Unknown reference')
    return a.assign(z=ref)


def chunks(a,kind):
    u=coords(a,kind)
    for start in range(0,len(a),BATCH):
        batch=u.iloc[start:start+BATCH]
        yield batch,FOLDER/f'{kind}_{start:06d}.npz'


def validate(z,b):
    for key,true in [('edges',EDGES),('cuts',CUTS),('ids',b.id.values),('ref',b.z.values),
                     ('ra',b.ra.values),('dec',b.dec.values)]:
        np.testing.assert_array_equal(z[key],true)
    np.testing.assert_allclose(b[['guard8','guard30']].values,z['guard'])


def load(a,kind='best',choice=1):
    p=np.empty((len(a),2,len(EDGES),len(CUTS)+1,2))
    totals=None
    assert (a.index.values==np.arange(len(a))).all()
    assert choice in [0,1,3,4]
    for b,file in chunks(a,kind):
        with np.load(file) as z:
            validate(z,b)
            if totals is None:
                totals=z['totals']
            np.testing.assert_array_equal(z['totals'],totals)
            p[b.index.values]=z[f'x{choice}']
    return p,totals[0,choice]/totals[1,choice]


def run(resume,kinds):
    a=table()
    start=monotonic()
    FOLDER.mkdir(exist_ok=True)
    sky=Sky()
    print('LRG grid ready',len(a),kind_info(kinds),round(monotonic()-start,1),flush=True)
    for kind in kinds:
        for b,file in chunks(a,kind):
            if resume and file.exists():
                with np.load(file) as z:
                    validate(z,b)
                    np.testing.assert_equal(z['totals'],sky.totals)
                continue
            h=sky.counts(b,edges=EDGES,cuts=CUTS)
            cov=coverage(h,EDGES)
            np.testing.assert_allclose(cov,b[['guard8','guard30']].values)
            # Store only the data and independent background components. Re-use guard for cuts.
            parts={f'x{j}':h[:,:2,:,:,:,j] for j in [0,1,3,4]}
            atomic(file,ids=b.id.values,ref=b.z.values,ra=b.ra.values,dec=b.dec.values,
                   edges=EDGES,cuts=CUTS,totals=sky.totals,guard=cov,**parts)
            print(file.name,round(monotonic()-start,1),flush=True)
            del h,parts


def kind_info(kinds):
    if not set(kinds)<=set(['best','wh']):
        raise ValueError('Unknown reference requested')
    return ','.join(kinds)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--resume',action='store_true')
    parser.add_argument('--reference',choices=['best','wh','both'],default='both')
    opt=parser.parse_args()
    run(opt.resume,['best','wh'] if opt.reference=='both' else [opt.reference])
