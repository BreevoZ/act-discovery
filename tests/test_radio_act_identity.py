import numpy as np
import pandas as pd
from actx import radio_act_identity as p


def test_shared_ratio_and_cancellation():
    a=p.a
    rng=np.random.default_rng(3384)
    n=540
    v=pd.DataFrame(dict(odd=rng.normal(size=n),even=rng.normal(size=n),
          flux=rng.uniform(22.,70.,n),ra=rng.uniform(0.,18.,n),area='south'))
    label=rng.normal(-.3,.15,n)
    v['alpha']=(label+.056*v.odd)/a.d.RATIO
    v['alternate']=label/a.RATIO
    v['sumss_flux']=v.flux*np.exp(-v.alpha*a.d.RATIO)
    v['radio']=v.flux*np.exp(-label)
    y=np.c_[.7*label+.028*v.odd,.2*label-.01*v.odd]
    z=p.identity(v,y,a.s.region(v.ra.values,3))
    np.testing.assert_allclose(z['linear'],-.056,atol=1.e-11)
    np.testing.assert_allclose(z['linear_887'][:,0],.04,atol=1.e-11)
    np.testing.assert_allclose(z['linear_887'][:,1],-.05,atol=1.e-11)
    np.testing.assert_allclose(z['remainder'],0.,atol=1.e-11)
