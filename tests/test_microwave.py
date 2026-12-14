import numpy as np
import pytest
from actx import microwave as h


def test_two_directions_with_unequal_support():
    rng=np.random.default_rng(454)
    sky=rng.integers(0,8,size=160)
    labels=rng.integers(-1,2,size=(2,len(sky)))
    labels[1,sky==1]=-1
    values=rng.normal(size=(2,len(sky),3))
    def reference(use):
        output=[]
        for p,z in zip(labels,values):
            terms=[]
            w=[]
            for code in np.unique(sky[use]):
                k=use&(sky==code)
                a,b=z[k&(p==0)],z[k&(p==1)]
                if len(a)*len(b)>0:
                    terms.append(a.mean(axis=0)-b.mean(axis=0))
                    w.append(1./(1./len(a)+1./len(b)))
            output.append(np.average(terms,axis=0,weights=w))
        return np.mean(output,axis=0)
    stats,(code,w,z)=h.s.table(sky,list(zip(labels,values)))
    est,se,loo=h.s.estimate(w,z)
    np.testing.assert_allclose(est,reference(sky>=0),atol=1.e-13)
    for i,b in enumerate(code):
        np.testing.assert_allclose(loo[i],reference(sky!=b),atol=1.e-13)
    with pytest.raises(ValueError,match='support'):
        h.s.table(sky,[(np.zeros(len(sky),int),values[0])])


def test_eligible_controls_and_directions():
    data=[]
    for i in range(5):
        flags=np.ones((2,6),bool)
        if i in (1,2):
            flags[0,3]=False
        if i in (1,2,3):
            flags[1,2]=False
        z=np.full((2,4,4),float(i))
        data.append(dict(value=z,flags=flags))
    count,value=h.controls(data)
    np.testing.assert_array_equal(count,[[4,2],[1,1]])
    np.testing.assert_array_equal(value[0,0],[2.5,3.5,2.5,2.5])
    np.testing.assert_array_equal(value[1,1],[4.,4.,4.,4.])
    np.testing.assert_array_equal(value[:,4:],0.)


def test_injected_parallel_component():
    a,b=np.mgrid[:3,:3]
    tag=np.array([0,-1,1])
    x,y=np.tile(tag[a].ravel(),7),np.tile(tag[b].ravel(),7)
    sky=np.repeat(np.arange(7),9)
    z=np.zeros((len(x),1,4))
    z[:,0,2]=sky+2.*(x==0)
    z[:,0,3]=2.*sky+4.*(y==0)
    groups=h.groupings((x,x,y),z)
    for key,target in [('radial',3.),('transverse',0.),('radial_y',4.)]:
        stats,_=h.s.table(sky,groups[key])
        assert stats[0]['value']==pytest.approx(target)
