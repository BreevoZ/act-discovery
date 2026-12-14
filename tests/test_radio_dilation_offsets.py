import numpy as np
import pytest
from actx import radio_dilation_offsets as z


@pytest.mark.parametrize('n',list(range(1,12))+[401,748])
def test_batch_endings(monkeypatch,n):
    ra=np.arange(n,dtype=float)
    dec=ra+17.
    def legacy(area,x,y):
        assert area=='south'
        np.testing.assert_equal(x[:n],ra)
        np.testing.assert_equal(y[:n],dec)
        np.testing.assert_equal(x[n:],ra[-1])
        assert 0<=len(x)-n<5
        return ((x+2*y)%256).astype(np.uint8).reshape(-1,5)
    monkeypatch.setattr(z.d.b,'clearance',legacy)
    result=z.d.measure_new('south',ra,dec)
    np.testing.assert_array_equal(result,(ra+2*dec)%256)


def test_footprint_only_eligibility():
    z0=np.array([[255,3,1,1],[3,3,3,3],[1,1,1,255],[7,7,7,7]],np.uint8)
    v={'flags':z0[:,None,:]}
    keep,avg=z.offsets(v,0)
    np.testing.assert_equal(keep,[True,True,False,True])
    np.testing.assert_equal(avg[:,0],[.5,0.,1.,1.])
    np.testing.assert_equal(avg[:,1],[.5,0.,1.,0.])
    np.testing.assert_equal(z.offsets(v,0,4)[0],[False,True,False,True])


def test_relative_passes_and_weighting():
    count=np.array([[2,3],[4,7],[0,2],[1,5]])
    ii=np.concatenate([np.repeat(np.arange(len(count)),a) for a in count.T])
    f=np.r_[np.full(count[:,0].sum(),50.),np.full(count[:,1].sum(),10.)]
    v={'center':np.where(f==50.,3,255).astype(np.uint8),'flux':f,
       'flags':np.full((len(f),1,4),255,np.uint8)}
    x,n,k=z.rows((np.arange(4),np.arange(4),ii,v),0)
    np.testing.assert_equal(x.cell,[0,1,3])
    np.testing.assert_allclose(x.w,1./(1./n+1./k))
    np.testing.assert_equal(x.y[:,x.names.index(('gap','difference','S0'))],-1.)
