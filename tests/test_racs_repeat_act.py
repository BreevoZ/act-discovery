import numpy as np
from actx import racs_repeat_act as m


def test_within_cell_association_and_singletons():
    x=np.array([.1,.2,.4,-.3,.1,.7,.8,.5])
    y=np.arange(8)%2
    cells=np.array([2,2,2,4,4,4,7,9])
    s=m.Sample(np.arange(8),y,cells,{})
    arr=np.tile(x[:,None],(1,len(m.c.NAMES)))
    keep=np.ones(8,bool)
    out=[]
    val=s.fit(keep,arr,out)
    assert [k['used'] for k in out]==[3,3]
    assert out[0]['cells']==2
    np.testing.assert_allclose(val,.5*(.2-.25+.2-.1),atol=1.e-14)
    keep[1]=False
    np.testing.assert_allclose(s.fit(keep,arr),.1,atol=1.e-14)


def test_update_changes_only_calibration_columns():
    rng=np.random.default_rng(215)
    n=10
    vals=rng.uniform(size=(n,len(m.c.NAMES)))
    u,v=rng.uniform(size=(2,n))+1.j*rng.uniform(size=(2,n))
    totals=(np.full((n,4),2),np.ones((n,4)),np.tile(u[:,None],4),np.tile(v[:,None],4))
    fit=m.c.score(u,v,totals)
    old=vals.copy()
    m.update(vals,u,v,fit)
    np.testing.assert_allclose(vals[:,0],old[:,0])
    np.testing.assert_allclose(vals[:,1],0.)
    np.testing.assert_allclose(vals[:,2],old[:,0])
    np.testing.assert_allclose(vals[:,m.c.NAMES.index('ref1')],abs(u)**2)
    np.testing.assert_allclose(vals[:,m.c.NAMES.index('ref2')],abs(v)**2)
