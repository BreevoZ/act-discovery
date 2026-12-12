"""S2. Optical-threshold sample, pressure and convergence maps."""
import numpy as np
from .pivotal_pairs import INFO,DERIVED
from .bridge_measure import atomic
from .lensing import measure
from .mark_pressure import sky,KEYS,LEGACY
from .cap_mask import good_caps
from .bridge_measure import pairs
import pandas as pd

FILE=DERIVED/'edge_maps.npz'


def main():
    a=pd.read_csv(INFO,float_precision='round_trip')
    chosen=a.selected&((a.spec==1)|(a.z>.70))
    k=np.flatnonzero(chosen)
    u=a.iloc[k]
    ok=good_caps('mask4',u.ra.values,u.dec.values,np.full(len(u),17.))
    k=k[ok]
    b=a.iloc[k].reset_index(drop=True)
    p=pairs('photo')
    assert not (b.id.isin(p.ida)|b.id.isin(p.idb)).any()
    print('wide',len(b),flush=True)
    data=measure(b)
    print('overlap',sum(data['baseline_mask']>.99),flush=True)
    data.update(sky(b,KEYS))
    data.update(sky(b,LEGACY))
    for key in ['mask','sources','inpaint']:
        data[key]=good_caps(key,b.ra.values,b.dec.values,np.full(len(b),17.))
    atomic(FILE,index=k,ids=b.id.values,**data)


def read(a):
    with np.load(FILE) as z:
        k=z['index']
        np.testing.assert_equal(z['ids'],a.id.values[k])
        return k,{j:z[j] for j in z.files if j not in ['index','ids']}


if __name__=='__main__':
    main()
