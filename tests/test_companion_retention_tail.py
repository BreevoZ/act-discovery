import numpy as np
from actx import companion_retention_tail as x


def test_sum_over_control_and_central_occurrences_of_one_source():
    h=x.m.match(np.repeat([0,1,2],4),[],np.arange(12)%2==0,np.arange(12)%2==1)
    keep=np.arange(12)%4!=0
    b,c=x.r.support(h,keep)
    v=dict(row=np.array([0,2,1,4,6,10]),slot=np.array([0,3,0,0,0,2]),
           dist=np.full(6,2.),win=np.ones(6,bool),flux=np.array([300.,300.,5.,1.,20.,300.]),
           source=np.array([3,3,4,5,6,3]))
    drop,largest=x.concentrate(v,12,b,c)
    d=next(z for z in largest if z['outcome']=='raw' and z['nvss_row']==3)
    assert d['on']==1 and d['control']==2
    assert np.isclose(d['effect'],-300.*(1.+2./8.)/6.)
    assert np.isclose(d['without'],19./6.)
    a=next(z for z in drop if z['order']=='brightest' and z['removed']==1 and z['outcome']=='raw')
    assert np.isclose(a['remainder'],d['without'])
