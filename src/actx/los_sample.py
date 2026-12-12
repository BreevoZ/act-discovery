"""R. All-sky WH24 selection restricted by reserved DESI DR1 random coverage."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .lrg_catalog import catalog,area,DEPTH,ARCMIN,keep,DERIVED
from .robustness import xyz
from .neighbor_stats import bcg_table
from .surroundings import wh_table
from .aperture_pairs import E
from .angular_analysis import OUT

FILE=DERIVED/'los_targets.csv'


def covered(a,rows):
    q=rows[rows[:,5]==2.]
    tree=cKDTree(xyz(q[:,0],q[:,1]))
    pos=xyz(a.ra.values,a.dec.values)
    return np.column_stack([tree.query_ball_point(pos,2*np.sin(.5*r*ARCMIN),workers=5,
                           return_length=True)/(DEPTH/3.*area(r)) for r in (8.,30.)])


def sample():
    a=pd.read_csv(FILE,float_precision='round_trip')
    assert a.id.is_unique and keep(a[['guard8','guard30']].values).all()
    return a


def main():
    start=monotonic()
    w=wh_table()
    a=w[w.z.between(.4,1.1)&w.mass.between(.47,3.)].copy()
    print('optical eligible',len(a),flush=True)
    cov=covered(a,catalog())
    select=keep(cov)
    a['guard8'],a['guard30']=cov.T
    a=a[select].copy()
    for key,v in bcg_table(w).items():
        a[key]=v[a.index]
    a['logM']=np.log10(a.mass)
    a['logN']=np.log10(a.Ngal)
    a['logR']=np.log10(a.r500)
    a['S']=a.logR-a.logM/3.+2.*np.log10(E(a.z))/3.
    a['zW1']=a.zmag-a.w1mag
    a.to_csv(FILE,index=False)
    f=a.groupby(['spec','source',a.z.gt(.7).rename('above_z07'),a.mass.ge(1).rename('mass_ge_1')]).agg(
        objects=('id','size'),mass=('mass','mean'),z=('z','mean'),sky8=('guard8','mean'),sky30=('guard30','mean'))
    f.to_csv(OUT/'los_selection.csv',float_format='%.12g')
    print('covered',len(a),round(monotonic()-start,1),flush=True)
    print(f.round(3))


if __name__=='__main__':
    main()
