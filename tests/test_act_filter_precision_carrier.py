from decimal import Decimal, localcontext
import numpy as np
from actx import act_filter_precision_carrier as a


def test_dyadic_rotation():
    for bits in (32,74,96,126):
        p=a.phase(bits)
        c=1<<bits
        assert len(p)==24 and p[0]==c and p[12]==-c
        with localcontext() as ctx:
            ctx.prec=70
            x=Decimal(2).sqrt()
            y=Decimal(3).sqrt()
            step=x*(y+1)/4
            seq=[Decimal(1),step]
            for _ in range(22):
                seq.append(2*step*seq[-1]-seq[-2])
            assert max(abs(z*c-v) for z,v in zip(seq,p))<2
        assert max(abs(v) for v in p*p+np.roll(p,6)**2-c*c)<6*c


def test_modulation_near_each_boundary():
    m=255
    kern=a.k.make(m,21600-a.WIDTH)
    assert a.validate(kern)<1.e-13
    x=np.arange(-m,m+1)*np.pi/21600.
    limit=1800*a.ORDERS-a.WIDTH
    low=.91*np.cos(x*limit[:,None]+.31)
    inputs=a.k.scaled(low.astype(np.float32))
    out=a.apply(kern,inputs,1)
    assert (np.triu(out.margin())<=0).all()
    for j in range(10):
        assert np.diag(out.lower())[j]==0.
    expected=kern.evidence(inputs,1)
    np.testing.assert_array_equal(abs(expected.value)*(1<<96),out.value[:,-1])
    assert (out.lower(2)<=out.lower()).all()


def test_consistent_witness_and_composite():
    rng=np.random.default_rng(125)
    z=rng.normal(size=(2,511)).astype('f4')
    y=np.stack([np.arange(511)]*2)
    meta=dict(n=512,area='a',direction='east',layer='triple')
    rows,wide,cases,stress=a.details(meta,y,y,z)
    for r,w,c in zip(rows,wide,cases,strict=True):
        assert r['peak']<=w['peak'] and r['median']<=w['median']
        assert int(c['gap'])==int(c['modulus'])-sum(int(c[k]) for k in ('penalty','radius','leakage'))
        assert r['peak']==int(c['gap'])/int(c['scale'])
    assert len(stress)==len(a.b.COUNTS)
