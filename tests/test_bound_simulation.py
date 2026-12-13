import numpy as np
from actx import bound_simulation as c


def test_sharp_shared_galaxies():
    rng=np.random.default_rng(48182)
    w,x=c.fields(rng,500,'mixture')
    assert (w>0.).sum()>4000
    np.testing.assert_allclose(w[w>0.],.1)
    k=(x[:,:,0]>=1.-1.e-11)&(w>0.)
    assert 90<k.any(axis=1).sum()<210
    np.testing.assert_allclose(x[k],1.,atol=1.e-10)
    assert (k.sum(axis=1)[k.any(axis=1)]==(w[k.any(axis=1)]>0.).sum(axis=1)).all()


def test_regional_simulation_shape():
    r=c.simulation(draws=8,regions=16,fields_per_region=3,batch=4)
    assert len(r)==4*3*5
    assert np.isfinite(r.select_dtypes(include=np.number).values).all()
    for _,t in r.groupby(['model','quantity']):
        assert t.measured.nunique()==1
    assert ((r.coverage>=0.)&(r.coverage<=1.)).all()
