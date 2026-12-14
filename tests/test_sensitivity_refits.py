import numpy as np
import pandas as pd
from actx import sensitivity_refits as r


def test_failures_do_not_vanish_and_delete_se():
    meta=dict(width=6,offset=0,field='y4',groups=3,seed=517,status='ok',
              outcome='below',error=0.,cells=1,peak_t=.5)
    def trial(v,kind):
        return {**meta,'kind':kind,**{k:v for k in r.KEYS}}
    rows=[trial(3,'original')]
    rows.extend(trial(x,'delete') for x in [1.,2.,3.])
    rows.extend(trial(x,'bootstrap') for x in [1.,2.,3.,4.])
    rows.append({**trial(-100.,'bootstrap'),'status':'matrix'})
    out=list(r.summarize(pd.DataFrame(rows)))
    assert len(out)==2*len(r.KEYS)
    assert out[0]['failures']==0
    np.testing.assert_allclose(out[0]['se'],2/np.sqrt(3.))
    assert out[-1]['valid']==4 and out[-1]['failures']==1
    np.testing.assert_allclose(out[-1]['mean'],2.5)
    assert out[-1]['end_peak']==4 and out[-1]['interior_peak']==0
