from itertools import product
import numpy as np
import pytest
from actx import inverse_local as m


def test_integrating_shared_local_products_and_retaining_distant_centering():
    # Real indices 0 and 1 are used in test templates, 2 and 3 in training.
    # Index 4 is used by a distant optical patch only.
    common=m.a.count_common([np.array([0,1]),np.array([2,3,4]),np.array([2,3])],5)
    train=np.zeros((3,3))
    train[0,2]=1.
    far=m.partition(common,train)
    np.testing.assert_array_equal(far[0],[0,1,1])
    mean=np.zeros((3,1,1))
    mean[0]=.8+1.7
    x=[]
    for half in product([0.,2.],repeat=5):
        mark=np.array(half)
        def w(*indices):
            return mark[list(set(indices))].prod()
        core=sum(b*(3.*w(i,0,1)-w(i,1)) for i,b in enumerate([.6,.3]))
        local=sum(b*(.2*w(i,0,1)-.1*w(i,0)) for i,b in enumerate([.8,1.7]))
        external=1.5*w(2,3)-.6*w(2,4)+.4*w(3)
        distant=external*(.8*w(0)+1.7*w(1))
        kernel=core-local-distant
        full=.9*2.-2.5*(.1+1.3)
        delta=np.array([0.,external-1.3,0.])[:,None]
        reduced=m.folded(mean,far,delta)[0,0]
        change=(1.+w(2)+.7*w(2,3))/(2.+w(3))-2.7/3.
        x.append((kernel-full,reduced,(kernel-full)*change,reduced*change))
    # Exact conditional average over the first two independent marks.
    avg=np.array(x).reshape(4,8,4).mean(axis=0)
    np.testing.assert_allclose(avg[:,0],avg[:,1],atol=1.e-13)
    np.testing.assert_allclose(avg[:,2],avg[:,3],atol=1.e-13)
    assert abs(avg[:,3].mean())>.01
    assert abs(avg[:,1].mean())<1.e-13


def test_reject_unresolved_identity():
    # Optical patch 1 touches both patch 0 and one of patch 0's training patches.
    common=m.a.count_common([np.array([0]),np.array([0,1]),np.array([1])],2)
    with pytest.raises(ArithmeticError,match='intersects both'):
        m.partition(common,np.eye(3,k=2))
