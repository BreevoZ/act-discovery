"""M2. Neighbors of spectroscopic systems in the complete WH24 angular footprint."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .bridge_measure import atomic
from .bridge_pairs import LIGHT,midpoints
from .exclusion import arcmin_mpc
from .geometry import ARCMIN
from .robustness import xyz
from .surroundings import wh_table
from .fetch import DERIVED

PATH=DERIVED/'aperture_pairs.npz'
VMAX=48000.
DMAX=3.10
XMAX=1.65


def E(z):
    return np.sqrt(.3*(1+z)**3+.7)


def find(w,workers=5,batch=6000):
    """Query a conservative radius at the smaller possible redshift."""
    a,d,z,spec=[w[k].values for k in ['ra','dec','z','spec']]
    v=LIGHT*np.log1p(z)
    parent=np.flatnonzero((z>=.12)&(z<=.7))
    target=parent[spec[parent]==1]
    xyzs=xyz(a,d)
    tree=cKDTree(xyzs[parent])
    # For z<0.7 the angular size of 1 Mpc decreases with redshift.
    nearby=np.maximum(.12,np.expm1((v[target]-VMAX)/LIGHT))
    reach=2*np.sin(.5*DMAX*arcmin_mpc(nearby)*ARCMIN)*1.000001
    r1=arcmin_mpc(z)*E(z)**(-1./3.)
    start=monotonic()
    chunks=[]
    for b in range(0,len(target),batch):
        sl=slice(b,b+batch)
        ids=target[sl]
        lists=tree.query_ball_point(xyzs[ids],reach[sl],workers=workers,return_sorted=True)
        i=np.repeat(ids,list(map(len,lists)))
        j=parent[np.concatenate(lists).astype(int)]
        use=((spec[j]==0)|(i<j))&(abs(v[i]-v[j])<VMAX)
        i,j=i[use],j[use]
        ra,dec,sep,_=midpoints(a[i],d[i],a[j],d[j])
        dm=sep/arcmin_mpc(.5*(z[i]+z[j]))
        f=sep/r1[i]
        g=sep/r1[j]
        keep=((spec[j]==1)&(dm<DMAX))|(f<XMAX)|(g<XMAX)
        chunks.append(dict(i=i[keep],j=j[keep],ra=ra[keep],dec=dec[keep],distance=dm[keep],
                           x=f[keep],other_x=g[keep],sep=sep[keep],dv=(v[j]-v[i])[keep]))
        if b%(batch*8)==0:
            print('Spectroscopic targets',b+len(ids),'of',len(target),'seconds',round(monotonic()-start,1),flush=True)
    return {k:np.concatenate([u[k] for u in chunks]) for k in chunks[0]}


def read(w):
    with np.load(PATH) as data:
        np.testing.assert_array_equal(w.id.values,data['ids'])
        return pd.DataFrame({k:data[k] for k in data.files if k!='ids'})


def main():
    w=wh_table()
    data=find(w)
    assert (w.spec.values[data['i']]==1).all()
    print('Pairs',len(data['i']),'both spec',w.spec.values[data['j']].sum())
    atomic(PATH,**data,ids=w.id.values)


if __name__=='__main__':
    main()
