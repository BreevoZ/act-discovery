import numpy as np
import pandas as pd
from astropy.coordinates import angular_separation
from astropy.cosmology import FlatLambdaCDM
from actx.physical_pairs import Neighborhoods,LIMIT,distance


def test_physical_pairs():
    rng=np.random.default_rng(215342)
    a=pd.DataFrame(dict(ra=[.01,11.,302.,118.3],dec=[4.,66.,-11.,25.],z=[.52,.8,.4,1.08]))
    items=[]
    for x,y,z in a.itertuples(index=False,name=None):
        n=850
        items.append(np.column_stack([(x+rng.normal(size=n)*.4)%360,y+rng.normal(size=n)*.31,
                                      rng.uniform(.4,1.1,n),rng.uniform(.1,3.,n),rng.integers(1,6,n),
                                      rng.integers(0,3,n),rng.uniform(.5,1.5,n)]))
    data=np.concatenate(items)
    ref=Neighborhoods(data)
    u=ref.pairs(a)
    rows=data[data[:,5]!=2.]
    theory=FlatLambdaCDM(70,.3).angular_diameter_distance(a.z.values).value
    np.testing.assert_allclose(theory,distance(a.z),rtol=1.e-11)
    for i,(x,y,z) in enumerate(a.itertuples(index=False,name=None)):
        ang=angular_separation(*np.deg2rad([x,y]),np.deg2rad(rows[:,0]),np.deg2rad(rows[:,1]))
        take=ang*theory[i]<=LIMIT
        m=u['i']==i
        np.testing.assert_allclose(u['r'][m],ang[take]*theory[i],atol=5.e-11)
        np.testing.assert_allclose(u['u'][m],(rows[take,2]-z)/(1.+z))
        np.testing.assert_equal(u['w'][m],rows[take,3])
        np.testing.assert_equal(u['g'][m],rows[take,5])


def test_annulus_filter():
    from actx.radial_filter import jump
    from numpy.polynomial.legendre import leggauss
    grid,w=leggauss(50)
    h=.5
    v=np.r_[.5*h*(grid-1),.5*h*(grid+1)]
    z=np.tile(.5*h*w,2)
    for edge in (2.,4.):
        for D in [80.,1000.,1500.]:
            r=edge+v
            J=z*jump(r,D,edge,h)*2*np.pi*D*np.sin(r/D)
            for model in [1.+v,v*v,2.-v+(v>0)*.2*v]:
                np.testing.assert_allclose(J@model,0.,atol=1.e-12)
            for sign in [-1.,1.]:
                injection=.72*(sign*v>0)+.3+.15*v
                np.testing.assert_allclose(J@injection,sign*.72,atol=1.e-12)


def test_profile_counts_and_exact_area():
    from actx.radial_filter import profile,shell,EDGES
    rng=np.random.default_rng(551)
    i=rng.integers(0,3,5000)
    r=rng.uniform(.6,6.12,len(i))
    w=rng.normal(size=len(i))
    D=np.array([800.,1200.,1600.])
    p=profile(i,r,w,D)
    for j in range(3):
        sel=i==j
        counts=np.histogram(r[sel],EDGES,weights=w[sel])[0]
        area=np.diff(shell(EDGES,D[j]))
        np.testing.assert_allclose(counts,p[j]*area,atol=1.e-11)


def test_combined_covariance_shared_cells():
    from actx.radial_stats import combine
    parts=[]
    coords=[[10,11,14],[9,10,14]]
    for j,sky in enumerate(coords):
        parts.append(dict(n=10+j*20,active=10,cells=np.array(sky),B=np.array([[float(j)]]),
                          Z=np.array([1,3,-4])[:,None,None]))
    c=combine(parts)
    np.testing.assert_equal(c['cells'],[9,10,11,14])
    np.testing.assert_allclose(c['Z'].ravel(),[.75,2.5,.75,-4.])
    np.testing.assert_allclose(c['B'],.75)
