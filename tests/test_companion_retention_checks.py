import numpy as np
import pytest
from actx import companion_retention_checks as c


def test_ratio_deletion_and_pairing():
    a=np.array([[1.,3.],[22.,4.],[8.,1.],[2.,11.]])
    b=np.array([[5.,9.],[24.,9.],[11.,5.],[4.,19.]])
    r=c.rate(c.stats(a),c.stats(b))
    d=[]
    for j in range(4):
        k=np.arange(4)!=j
        x=a[k].sum(axis=0)/b[k].sum(axis=0)
        d.append(x[0]-x[1])
    np.testing.assert_allclose(r['se'],np.sqrt(3.)*np.std(d))
    with pytest.raises(ArithmeticError):
        c.rate(a,-b)


def test_flux_and_joint_partitions():
    f=np.array([2.,5.,14.9,15.,50.,100.,300.,1000.,12.,18.])
    v=dict(flux=f,compact=np.arange(10)%2,dist=np.array([10.]*9+[11.]),
           other=np.full(10,17.),next_radio=np.full(10,32.),win=np.arange(10)!=8,
           row=np.arange(10),slot=np.zeros(10,int))
    g=dict(required=np.arange(10)[:,None]*10000)
    d={k:t for k,t,_ in c.definitions(g,v)}
    for keys in [['joint','alone'],['compact','extended'],['ge'+str(j) for j in c.EDGES]]:
        np.testing.assert_equal(sum(d[k].astype(int) for k in keys),d['base'])
    assert d['ge300'].sum()==2
    assert d['ge5'].sum()==2
