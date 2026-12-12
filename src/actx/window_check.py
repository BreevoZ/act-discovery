"""Independently re-enumerate forbidden pairs using a completely different query bound."""
import numpy as np
import pandas as pd
from astropy.coordinates import angular_separation
from scipy.spatial import cKDTree
from scipy.special import roots_legendre
from .surroundings import wh_table
from .fetch import ROOT


def distance(z):
    """Angular diameter distance in Mpc by Gauss-Legendre quadrature."""
    x,w=roots_legendre(32)
    t=.5*z[:,None]*(x+1)
    d=(.3*(1.+t)**3+.7)**-.5@w
    return (299792.458/70.)*.5*z*d/(1+z)


def repeat_search(w):
    # The released redshifts have four decimals. Tabulate at twice this resolution.
    n=np.rint(w.z.values*10000).astype(int)
    np.testing.assert_allclose(n/10000,w.z.values,atol=1.e-12)
    da=distance(np.arange(n.max()*2+1)/20000)
    a,d=np.deg2rad([w.ra.values,w.dec.values])
    pos=np.stack([np.sin(d),np.sin(a)*np.cos(d),np.cos(a)*np.cos(d)],axis=1)
    tree=cKDTree(pos)
    r=w.r500.values
    # Attribute each pair to the lower-redshift member. Allow every partner
    # the largest physical radius in the whole catalog regardless of redshift.
    radius=1.51*r.max()/np.minimum(da[2*n],da[-1])
    pairs=[]
    for k in range(0,len(n),25000):
        sl=slice(k,k+25000)
        lists=tree.query_ball_point(pos[sl],radius[sl],workers=4,return_sorted=True)
        i=k+np.repeat(np.arange(len(lists)),[len(a) for a in lists])
        j=np.concatenate(lists)
        keep=(n[i]<n[j])|((n[i]==n[j])&(i<j))
        i,j=i[keep],j[keep]
        z=(n[i]+n[j])/20000
        ok=(n[j]-n[i])/10000<1.5*np.maximum(.04+.04*z,.15*z-.037)
        i,j=i[ok],j[ok]
        sep=angular_separation(a[i],d[i],a[j],d[j])
        q=sep*da[n[i]+n[j]]/np.maximum(r[i],r[j])
        ok=q<1.5
        pairs.append(np.column_stack([w.id.values[i[ok]],w.id.values[j[ok]],q[ok]]))
    return np.concatenate(pairs)


def main():
    v=repeat_search(wh_table())
    ref=pd.read_csv(ROOT/'results/window_cases.csv')
    def keyed(a,b,c):
        return {tuple(sorted([int(x),int(y)])):q for x,y,q in zip(a,b,c)}
    expected=keyed(ref.id_i,ref.id_j,ref.q)
    got=keyed(*v.T)
    assert len(expected)==len(v)==len(got)
    assert set(expected)==set(got)
    delta=max(abs(expected[k]-got[k]) for k in got)
    print('Matched',len(got),'nominal edges, maximum change in q',delta)
    assert delta<1.e-8


if __name__=='__main__':
    main()
