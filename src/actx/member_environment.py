"""Optical and ACT neighbor indicators for the high-redshift sensitivity checks."""
import numpy as np
from scipy.spatial import cKDTree
from astropy.io import fits
from .catalog import table
from .member_maps import inputs
from .mark_model import pred
from .sky_basis import Sources
from .geometry import ARCMIN
from .robustness import xyz
from .surroundings import wh_table
from .fetch import raw,DERIVED
from .bridge_measure import atomic

PATH=DERIVED/'member_catalog.npz'


def main():
    a,_,_=inputs()
    w=wh_table()
    src=Sources(w,fits.getheader(raw('cib4')))
    X,v=pred(a,src,w)
    with table('act') as h:
        tree=cKDTree(xyz(h['RADeg'],h['decDeg']))
        chord,j=tree.query(xyz(a.ra.values,a.dec.values),workers=4)
        dist=2*np.arcsin(chord*.5)/ARCMIN
    tbl=['target','neighbors','redshift','projected','nearest','nearest_z']
    atomic(PATH,ids=a.id.values,X=X,act=dist,**dict(zip(tbl,v.T)))


def read(a):
    with np.load(PATH) as f:
        np.testing.assert_equal(a.id.values,f['ids'])
        return {k:f[k] for k in f.files if k not in ['X','ids']}


if __name__=='__main__':
    main()
