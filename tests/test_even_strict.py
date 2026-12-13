import numpy as np
from actx import even_strict as s


def test_joint_coefficients_and_contrasts():
    rng=np.random.default_rng(813)
    n=12
    data={}
    for name in s.STAGES+['joint_usual']:
        a=rng.uniform(1.,2.,(n,len(s.o.d.INFO)))
        t=rng.normal(size=(n,1 if name in ['usual','strict_center'] else 4,2,4))
        if name=='joint_usual':
            a=data['joint'][0]
            t[:,0]=data['joint'][1][:,0]
        data[name]=a,t
    fits,_=s.summarize(data)
    table=s.compare(15000+np.arange(n),fits)
    t=table[(table.width==6.)&(table.signal=='center')&(table.radius==1.5)&(table.field=='B')]
    assert t.diagnostic.notna().sum()==8
    a=t[(t['sample']=='joint')&(t.reference=='both')].iloc[0]
    np.testing.assert_allclose(a.se,np.linalg.norm((fits['joint'][1]-fits['both'][1])[:,0,0,0])*np.sqrt(n/(n-1.)))
