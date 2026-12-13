"""Independent checks of foreground matching and ratio contrasts."""
import numpy as np
import pandas as pd
from actx import foreground_pairs as pair, foreground_stats as stats, foreground_depth as depth


def test_separation_and_state():
    a=pd.DataFrame(dict(ra=[0.,1.,2.,3.,4.],dec=0.,z=.50))
    b=a.copy()
    b['tile']=12
    b.loc[0,'ra']=359.9999
    b.loc[1,'ra']+=.00045
    b.loc[2,'ra']+=.004
    b.loc[3,'z']+=.02
    seen,actual=pair.counterpart(a,b)
    np.testing.assert_equal(seen,[1,-1,0,-1,1])
    np.testing.assert_equal(actual,2)
    np.testing.assert_equal(depth.majority(np.array([[1,1,1,2,2,2],[1,2,2,2,2,4],[3,3,4,6,2,1]])),[0,2,3])


def test_greedy():
    z=np.array([[0],[.2],[3.],[0.02],[1.04],[2.91],[9.]])
    ids,d=pair.greedy(z,np.arange(3),np.arange(3,7),1.)
    np.testing.assert_equal(ids,[[0,3],[2,5],[1,4]])
    np.testing.assert_allclose(d,[.02,.09,.84])


def test_depth_influences():
    rng=np.random.default_rng(3419)
    data=rng.lognormal(size=(40,3,2,len(pair.EDGES)-1,4))
    for key in ['high','raw','random','weight','low']:
        y,h,j=stats.contrast(data,.2,1,key)
        near=data[:,:,:,1:5,:].sum(axis=3)
        far=data[:,:,:,17,:]
        def objective(weights):
            a,b=(np.einsum('i,ijkm->jkm',weights,q) for q in (near,far))
            k=1 if key=='raw' else pair.SAMPLES.index(key)
            factor=b[:,:,0]/a[:,:,0] if key not in ('random','raw') else stats.area(15.,24.)/stats.area(.2,1)
            r=(a[:,:,k]/b[:,:,k])*factor-1
            return np.column_stack([r,r[:,0]-r[:,1]])
        np.testing.assert_allclose(y,objective(np.ones(len(data))),atol=1e-12)
        for i in (0,11,39):
            weight=np.ones(len(data))
            weight[i]=0.
            np.testing.assert_allclose(j[i],objective(weight),atol=1e-12)
            weight[i]=1+1.e-5
            u=objective(weight)
            weight[i]=1-1.e-5
            np.testing.assert_allclose(h[i],(u-objective(weight))/2.e-5,atol=2.e-7)
