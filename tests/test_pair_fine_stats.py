import numpy as np
import pytest
from actx import pair_fine_stats as s


@pytest.mark.parametrize('width',[1,10])
def test_remote_calibration(width):
    rng=np.random.default_rng(6207)
    n=31
    dec=rng.uniform(-16.,16.,n)
    pop=rng.uniform(.02,.04,(n,s.NB))
    x=np.eye(5)
    x[4]=s.s.Y+.12*s.T+.068*s.s.S
    gram=x@x.T
    y=pop[:,:,None,None]*gram/np.cos(np.deg2rad(dec))[:,None,None,None]
    cal=dict(x=np.arange(n)*1320,n=s.c.N,dec=dec,pop=pop,power=y,weight=rng.uniform(.3,.9,n))
    blocks=np.array([12010,15012,16042])
    data=dict(window=np.ones((3,1,s.NB+1)),dec=np.array([-18.,0.,11.]))
    r=s.regression(blocks,data,cal,60.,width)
    np.testing.assert_array_equal(r.weights>0.,r.distance>=60.)
    target=gram[None,None]/np.cos(np.deg2rad(data['dec']))[:,None,None,None]
    np.testing.assert_allclose(r.power,np.repeat(target,s.NB,axis=1))
    vec=s.FIELDS['delta']
    terms=rng.normal(size=(3,5,s.NB+1))
    terms[:,4,:s.NB]=terms[:,1,:s.NB]+.12*terms[:,2,:s.NB]
    raw,t,res=s.contract(terms,vec,s.s.gain(r.power,vec))
    np.testing.assert_allclose(res[:,:s.NB],0.,atol=2.e-13)
    np.testing.assert_array_equal(raw[:,-1],res[:,-1])
    np.testing.assert_array_equal(t,terms[:,2])


def test_cuts():
    x=s.CUTS
    assert x['inner'].sum()==60
    assert x['sharp'].sum()==80
    assert x['common'][-1]==0. and x['common'][0]==1.
    assert (np.diff(x['common'])<=0.).all()
    keys=['0_500','500_1000','1000_2000','2000_4000','4000_up']
    np.testing.assert_array_equal(np.stack([x[k] for k in keys]).sum(axis=0),x['all'])
