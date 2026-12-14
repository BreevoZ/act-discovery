import numpy as np
from actx import act_filter_precision_band as a


def test_evidence_and_stress():
    meta=dict(area='demo',direction='north',n=512,layer='triple')
    x=np.repeat(np.arange(4)[:,None],511,axis=1)
    y=np.tile(np.arange(511),(4,1))
    samples=np.sin(y*np.pi/64.)*.025
    samples[0]+=(-1.)**y[0]*1.e-8
    samples[2]+=(-1.)**y[2]*1.e-5
    raw=samples.astype(np.float32)
    record,tests,example,specific=a.compare(meta,x,y,raw,4000,a.k.scaled(raw))
    assert record['positive']==2 and record['changed']==0
    assert example['x']==2 and example['lower']<=1.e-5
    assert [t['positive'] for t in specific]==[1,0,1,0]
    assert all(b['count']<=c['count'] for b,c in zip(tests[1:],tests))
    assert a.digest(raw[0])==a.digest(raw[0].astype('>f4'))
    assert int(example['gap'])==abs(int(example['signal']))-int(example['radius'])-int(example['budget'])
    assert np.isclose(example['lower'],int(example['gap'])/int(example['divisor']))
    assert a.units('y4')==1 and a.units('tsznull')==1000000
