import numpy as np
from actx import microwave_label_sim as m


class Gaussian:
    def __init__(self,row,u,v):
        self.lat=(row-7560.+v)*m.m.STEP
        self.col=u

    def __getitem__(self,idx):
        y,x=idx
        lat=(y-7560.+.5)*m.m.STEP
        lon=((x-self.col+21600.)%43200.-21600.)*m.m.STEP
        d=m.a.distance(self.lat,lat,lon)[0]
        return np.exp(-4.*np.log(2.)*d/(m.FWHM*m.m.ARCMIN)**2)


def test_unit_response_versus_four_complete_synthetic_images():
    rows=np.array([42,1650,7560,9834])
    du=np.array([.7,-.5,.5,0.])
    dv=np.array([-.3,-.7,.5,0.])
    val=m.response(m.table(rows),du,dv)
    for k,row in enumerate(rows):
        im=Gaussian(row,du[k],dv[k])
        z=m.p.measure(np.array([0]),np.array([row]),[im]*4)
        np.testing.assert_allclose(z[0,1],val[k],atol=2.e-10)
    assert val[0,0]>0>val[1,0] and val[2,1]>0


def test_uniform_draws_have_no_preference_and_recover_signs():
    n=2048
    op=m.table(np.full(n,7560))
    noise=np.zeros((n,4,2))
    rng=np.random.default_rng(621)
    o=rng.choice([-1,1],(n,2))
    z=m.draw((op,noise,o,np.ones(n),np.zeros((n,2))),rng)
    assert np.max(abs(np.bincount(z['combined']['label'])/n-.25))<.03
    q=z['uniform60']
    np.testing.assert_equal(np.sign(q['image'][:,1])*o,m.p.CLASSES[q['label']])
    np.testing.assert_equal(z['inverted']['image'],-z['combined']['image'])
    np.testing.assert_allclose(z['uniform30']['image']*2,q['image'])
    assert not z['no_source']['image'].any()
