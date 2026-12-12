"""High-redshift sample for the registered count comparisons."""
import numpy as np
import pandas as pd
from .surroundings import wh_table
from .mark_sample import selected
from .mark_pressure import sky,KEYS,LEGACY
from .lensing import measure
from .bridge_measure import atomic,pairs
from .fetch import DERIVED

SAMPLE=DERIVED/'members.csv'
FIELDS=DERIVED/'members_maps.npz'


def main():
    w=wh_table()
    keep=(w.spec==0)&(w.z>.70)&(w.z<=1.10)&w.mass.between(1.,3.)
    a=selected(w,keep)
    p=pairs('photo')
    assert not (a.id.isin(p.ida)|a.id.isin(p.idb)).any()
    assert a['mask'].all()
    a.to_csv(SAMPLE,index=False)
    data=measure(a)
    print('Overlap',(data['baseline_mask']>.99).sum(),flush=True)
    data.update(sky(a,KEYS))
    data.update(sky(a,LEGACY))
    atomic(FIELDS,ids=a.id.values,**data)


def inputs():
    a=pd.read_csv(SAMPLE,float_precision='round_trip')
    with np.load(FIELDS) as z:
        np.testing.assert_equal(z['ids'],a.id.values)
        y={k:z[k] for k in KEYS+LEGACY}
        lens={k:z[k] for k in z.files if k!='ids' and k not in y}
    return a,y,lens


if __name__=='__main__':
    main()
