"""T2. Individual ACT fields for photometric 0.70 < z <= 1.10 at optical mass < 1."""
from time import monotonic
import numpy as np
import pandas as pd
from .surroundings import wh_table
from .aperture_pairs import E
from .mark_sample import selected
from .mark_pressure import sky,KEYS,LEGACY
from .lensing import measure
from .bridge_measure import atomic,pairs
from .fetch import DERIVED
from .edge_analysis import load
from .published import revised
from .measure import sky_blocks

SAMPLE=DERIVED/'external.csv'
FILE=DERIVED/'external_maps.npz'


def cells(a):
    return sky_blocks(a.ra.values,a.dec.values)


def eligible_training():
    a=revised(load()[0])
    return a[a.selected&np.isfinite(a.ref)].reset_index(drop=True)


def main():
    t=monotonic()
    w=wh_table()
    mask=(w.spec==0)&(w.z>.70)&(w.z<=1.10)&(w.mass>=.47)&(w.mass<1.)
    # Include systems above the radius cut only for diagnostics.
    a=selected(w,mask)
    a['ratio']=a.r500*E(a.z)**(2./3.)
    p=pairs('photo')
    train=eligible_training()
    assert not (a.id.isin(p.ida)|a.id.isin(p.idb)).any()
    a['shared']=np.isin(cells(a),cells(train))
    a['train']=a.id.isin(train.id)
    a['external']=(~a.shared)&(a.ratio<=.80)
    assert not (a.external&a.train).any()
    a.to_csv(SAMPLE,index=False)
    print('parent',mask.sum(),'wide',len(a),'disjoint',a.external.sum(),'shared',a.shared.sum(),
          'in train',a.train.sum(),round(monotonic()-t,1),flush=True)
    fields=measure(a)
    print('external overlap',(a.external&(fields['baseline_mask']>.99)).sum(),flush=True)
    fields.update(sky(a,KEYS))
    fields.update(sky(a,LEGACY))
    atomic(FILE,ids=a.id.values,**fields)


def inputs():
    a=pd.read_csv(SAMPLE,float_precision='round_trip')
    with np.load(FILE) as z:
        np.testing.assert_equal(z['ids'],a.id.values)
        g={k:z[k] for k in z.files if k!='ids'}
    return a,g


if __name__=='__main__':
    main()

