import numpy as np
import pytest
from actx import slab
from actx.repeat_measure import measure as independent
from actx.proximity import xyz,accumulate,rejected
from actx.edge_project import Projection,EDGES,ARCMIN
from actx.dual_fields import Radial,REMOTE,DISTANT,FILTERS


def test_lattice_response_and_measurement():
    n=243
    shape=(7,10,38)
    rng=np.random.default_rng(1929)
    cells=rng.integers(0,shape,size=(n,3))
    unit=(cells+rng.random(cells.shape))/np.array(shape)-.5
    p=xyz(2.*unit[:,0],2.*unit[:,1])
    t=.6+.16*unit[:,2]
    y,V,(H,L)=slab.measure(p,t,cells,shape)
    ref,var,_=independent(np.c_[p,t,np.ones((n,2))])
    np.testing.assert_allclose(y,ref[1,1:],atol=1.e-11)
    np.testing.assert_allclose(V.diagonal(),var[1,1:])
    D,_,_=accumulate(np.c_[p,t,np.ones((n,2))])
    A=Projection(D,rejected(p,None))
    h,a=A.weights(FILTERS[:,1:])
    R=Radial(t,None,np.ones(n),None,REMOTE,DISTANT)
    i,j=np.triu_indices(n,1)
    theta=np.arccos((p[i]*p[j]).sum(axis=1))/ARCMIN
    k=np.searchsorted(EDGES,theta,side='right')-1
    ang=(h[k]-a[i]-a[j])*(k>=0)[:,None]
    rad=R.weights(i,j)[:,0]
    dist=abs(cells[i]-cells[j])
    v=np.zeros_like(H)
    u=np.zeros_like(L)
    np.add.at(v,(dist[:,0],dist[:,1]),ang)
    np.add.at(u,dist[:,2],rad)
    np.testing.assert_allclose(H,v,atol=1.e-12)
    np.testing.assert_allclose(L,u,atol=1.e-12)


def test_finite_volume_covariance(monkeypatch):
    monkeypatch.setattr(slab,'power',lambda k:1./(1.+k))
    shape=(6,7,8)
    amp,mu2=slab.transfer(shape,d=1.,sigma=.3)
    w=amp*(1.6+.9*mu2)
    assert w[0,0,0]==0.
    # Use all orthogonal innovations, so the ensemble covariance is an exact matrix product.
    n=np.prod(shape)
    x=np.eye(n).reshape(n,*shape)
    g=np.fft.irfftn(np.fft.rfftn(x,axes=(1,2,3))*w,s=shape,axes=(1,2,3))
    truth=np.fft.irfftn(w*w,s=shape,axes=(0,1,2))
    np.testing.assert_allclose(g[:,0,0,0]@g.reshape(n,n),truth.ravel(),atol=1.e-12)
    np.testing.assert_allclose(truth,np.roll(truth[::-1,::-1,::-1],(1,1,1),axis=(0,1,2)))


def test_poisson_sampling():
    rng=np.random.default_rng(7611)
    v=np.array([[[30000.,0.],[50000.,20000.]]])
    cell,pos=slab.locations(rng,v)
    np.testing.assert_equal(cell,np.floor(pos))
    k=np.bincount(np.ravel_multi_index(cell.T,v.shape),minlength=4)
    np.testing.assert_equal(k[1],0)
    assert np.max(abs(k-v.ravel())/np.maximum(1.,np.sqrt(v.ravel())))<4.
    np.testing.assert_allclose((pos-cell).mean(axis=0),.5,atol=.005)

