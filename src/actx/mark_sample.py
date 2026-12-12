"""N. Optical selection before pressure and convergence comparisons."""
import numpy as np
import pandas as pd
from .cap_mask import good_caps
from .fetch import DERIVED,ROOT
from .surroundings import wh_table
from .aperture_pairs import E
from .neighbor_stats import bcg_table

SAMPLE=DERIVED/'marks.csv'


def sample():
    return pd.read_csv(SAMPLE,float_precision='round_trip')


def selected(w,keep):
    extra=bcg_table(w)
    a=w[keep].copy()
    for k,v in extra.items():
        a[k]=v[a.index]
    a['logM']=np.log10(a.mass)
    a['logR']=np.log10(a.r500)
    a['S']=a.logR-a.logM/3.+(2./3.)*np.log10(E(a.z))
    a['logN']=np.log10(a.Ngal)
    a['zW1']=a.zmag-a.w1mag
    print('Eligible optical',len(a),flush=True)
    keep=good_caps('mask4',a.ra.values,a.dec.values,np.full(len(a),17.))
    a=a[keep].copy()
    print('Wide mask',len(a),flush=True)
    for key in ['inpaint','sources','mask']:
        a[key]=good_caps(key,a.ra.values,a.dec.values,np.full(len(a),17.))
        print(key,a[key].sum(),flush=True)
    return a


def main():
    w=wh_table()
    a=selected(w,w.z.between(.15,.7)&w.mass.between(.47,3.)&((w.spec==1)|(w.mass<1.)))
    a.insert(a.columns.get_loc('zW1'),'primary',(a.spec==1)&(a.mass>=.7))
    a.to_csv(SAMPLE,index=False)


if __name__=='__main__':
    main()
