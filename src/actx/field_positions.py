"""Reconstruct the Z11 field samples without retaining any new microwave pixels."""
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from . import coherence_desi as d,transfer_weight
from .compact import signature,write_npz

cd,c,cg,cm,rl=d.cd,d.c,d.cg,d.cm,d.rl
BASE=rl.vd.FOLDER/'compact'/'field'
TAGS=['cmass','low_far','high_far','low_rest','high_rest']
LIMITS={'cmass':(.43,.70),**d.SAMPLES}


def tag_parts(tag):
    return ('cmass','discovery') if tag=='cmass' else tuple(tag.split('_'))


def table(items,tag,mask='gas'):
    t,sky=tag_parts(tag)
    return items[mask] if tag=='cmass' else items[t,sky,mask]


def originals():
    return {**cd.run(),**d.load()}


def dependency():
    return signature(Path(__file__),Path(d.__file__),cd.dependencies(),LIMITS)


def positions():
    """Keep just one bit map per position type in the original grid order."""
    p=BASE/'sky.npz'
    q=cg.data(pd.read_csv(cd.OUT/'cmass_manifest.csv'),'grid','act')
    g=cg.grid()
    ident=signature(dependency(),*q.values(),*[g[k].values for k in g])
    if not p.exists():
        a=d.candidates(q)
        b,_,_=cd.acquire(q,'act',{'act':transfer_weight.mask_only()},g)
        masks=np.zeros((4,len(g)),bool)
        masks[0,a.index]=True
        masks[1,a.index]=a.far.values
        masks[2,a.index]=a.strict.values
        masks[3,b.index]=True
        masks[3]&=masks[0]
        data=np.packbits(masks,axis=1)
        write_npz(p,data=data,ident=ident,digest=signature(data))
    with np.load(p,allow_pickle=False) as f:
        data=f['data']
        if str(f['ident'])!=ident or str(f['digest'])!=signature(data):
            raise ValueError('invalid grid masks')
    masks=np.unpackbits(data,axis=1,count=len(g)).astype(bool)
    if (masks.sum(axis=1)[[0,3]].tolist()!=[542931,142156] or
        np.any(masks[1]&masks[3]) or (masks[2]&masks[3]).sum()!=66465):
        raise ValueError('unexpected grid membership')
    a=g.loc[masks[0]].copy()
    a['far'],a['strict'],a['original']=masks[1:,masks[0]]
    return a


def masks(a,tag):
    tracer,sky=tag_parts(tag)
    if tracer=='cmass':
        return a.original.to_numpy()
    return a.far.to_numpy()==(sky=='far')


def reference(tracer):
    t=cg.cd.spectra('cmass' if tracer=='cmass' else 'lrg')
    lo,hi=LIMITS[tracer]
    return t[(t.z>lo)&(t.z<hi)]


def verify(t,a,n,x,y,keep):
    u=c.moments(a.block.values,n,x,y,keep)
    for k,v in u.items():
        np.testing.assert_allclose(t[k],v,atol=2.e-8,rtol=2.e-10,err_msg=k)


def observe(needed,items):
    """Constrain all rows and unmasked scatter matrices by the previous measurements."""
    start=monotonic()
    cg.dependencies()
    cd.verified_inputs()
    view=positions()
    print('position masks',len(view),round(monotonic()-start,2),flush=True)
    mapvals,metadata=cd.thermal(view,np.ones(len(view),bool))
    print('integrated',metadata,round(monotonic()-start,2),flush=True)
    for tracer,lim in LIMITS.items():
        search=[tag for tag in needed if tag_parts(tag)[0]==tracer]
        if not search:
            continue
        ref=c.Sample(reference(tracer),lim)
        for tag in search:
            base=table(items,tag)
            keep=masks(view,tag)&view.block.isin(base['block']).values
            a=view.loc[keep]
            n,x=c.observations(ref.count(a))
            y=mapvals[keep]
            verify(base,a,n,x,y,np.ones(len(a),bool))
            verify(table(items,tag,'clear'),a,n,x,y,a.strict.to_numpy())
            m=n>=2
            a=a.loc[m]
            print(tag,len(a),'Z11 matched',round(monotonic()-start,2),flush=True)
            yield tag,a,n[m],x[m],y[m]
        del ref
