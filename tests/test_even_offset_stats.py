import numpy as np
from actx import even_offset_stats as s


def test_families_and_simple_center_difference(monkeypatch):
    rng=np.random.default_rng(231)
    monkeypatch.setattr(s,'GEO',[(6.,0.)])
    monkeypatch.setattr(s,'DRAWS',1023)
    n=10
    h=len(s.d.CASES)
    a=np.ones((n,h,len(s.d.d.INFO)))
    y=rng.normal(size=(n,h,16,2,4))
    z=dict(block=12000+np.arange(n),info=a,total=y,qc=np.ones((n,h,4)))
    values,maximum,support=s.compute(z)
    assert (values.kind=='control').sum()==maximum.tests.iloc[0]==160
    assert values.adjusted.notna().sum()==12
    assert len(support)==5
    r=values[(values['mask']=='usual')&(values['mode']=='near')&(values.radius==1.5)
             &(values.field=='B')&(values.kind=='excess')&(values.name=='quadratic')].iloc[0]
    diff=y[:,0,0,0,0]-y[:,0,3,0,0]
    np.testing.assert_allclose([r.value,r.se],[diff.mean(),diff.std(ddof=1)/np.sqrt(n)])
    assert r.adjusted>=r.upper
