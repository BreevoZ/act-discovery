"""Separate the J2 optical-neighbor and target-only predictions of the N y statistic."""
from time import monotonic
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree
from .geometry import ARCMIN
from .sky_fit import fold,BUFFER
from .sky_basis import Sources,NCOL
from .mark_sample import sample
from .surroundings import wh_table
from .robustness import xyz
from .catalog import table
from .fetch import raw,DERIVED
from .bridge_measure import atomic


def response(d2,rows,sigma):
    """Heat kernel of a circular Gaussian source on its local tangent plane."""
    inv=rows[:,7:10]
    scale=1./(1.+2*inv*(sigma*ARCMIN)**2)
    t=inv*scale*d2[:,None]
    return rows[:,4:7]*scale*np.exp(-t)*(t<=.5*5.5**2)


def pred(a,src,w,batch=2500):
    i=pd.Index(w.id).get_indexer(a.id)
    assert (i>=0).all()
    n=len(a)
    r=16.5*ARCMIN
    step=np.rad2deg(np.arcsin(np.sin(r)/np.cos(np.deg2rad(a.dec.values))))
    assert (step<BUFFER-1.).all()
    with np.load(DERIVED/'sky_fit.npz') as z:
        ref=z['baseline'][:,:,0]
    f=fold(a.ra.values)
    values=np.zeros((n,6))
    X=np.zeros((n,NCOL))
    for j in range(0,n,batch):
        u=a.iloc[j:j+batch]
        ptr,ix=src.intersect(u.ra.values,u.dec.values,r,workers=4)
        b=j+np.repeat(np.arange(len(u)),np.diff(ptr))
        d=src.pos[ix]-src.pos[i[b]]
        d2=(2*np.arcsin(.5*np.sqrt(np.einsum('ij,ij->i',d,d))))**2
        q=response(d2,src.rows[ix],.75)-response(d2,src.rows[ix],3.)
        col=src.rows[ix,3].astype(int)[:,None]+np.arange(3)
        y=np.einsum('ij,ij->i',q,ref[f[b,None],col])
        own=i[b]==ix
        np.testing.assert_equal(b[own],np.arange(j,j+len(u)))
        values[j:j+len(u),0]=y[own]
        use=~own
        np.add.at(X,(b[use,None],col[use]),q[use])
        dz=abs(a.z.values[b]-w.z.values[ix])/(1.+a.z.values[b])
        for k,sel in enumerate([use,use&(dz<.04),use&(dz>=.04)]):
            values[j:j+len(u),k+1]=np.bincount(b[sel]-j,weights=y[sel],minlength=len(u))
        for k,sel in enumerate([use,use&(dz<.04)]):
            dist=np.sqrt(np.where(sel,d2,np.inf))/ARCMIN
            values[j:j+len(u),k+4]=np.minimum.reduceat(dist,ptr[:-1])
    np.testing.assert_allclose(values[:,1],values[:,2]+values[:,3],atol=1.e-11)
    for l in np.unique(f):
        np.testing.assert_allclose(values[f==l,1],X[f==l]@ref[l],atol=1.e-11)
    return X,values


def read(a,design=False):
    with np.load(DERIVED/'marks_catalog.npz') as z:
        np.testing.assert_equal(z['ids'],a.id.values)
        fields={k:z[k] for k in z.files if k not in ['ids','X']}
        if design:
            fields['X']=z['X']
    return fields


def main():
    start=monotonic()
    a=sample()
    w=wh_table()
    src=Sources(w,fits.getheader(raw('cib4')))
    X,values=pred(a,src,w)
    cols=['target','neighbors','redshift','projected','nearest','nearest_z']
    with table('act') as h:
        tree=cKDTree(xyz(h['RADeg'],h['decDeg']))
        chord,j=tree.query(xyz(a.ra.values,a.dec.values),workers=4)
        dist=2*np.arcsin(chord*.5)/ARCMIN
    atomic(DERIVED/'marks_catalog.npz',ids=a.id.values,X=X,act=dist,**dict(zip(cols,values.T)))
    print('Objects',len(a),'seconds',round(monotonic()-start,1))


if __name__=='__main__':
    main()
