import numpy as np
import pytest
from actx import inverse_overlap as x


def test_common_support_partition():
    labels=[np.array(y) for y in [[1,3],[1,2],[4],[2,5]]]
    q=x.count_common(labels,6)
    np.testing.assert_array_equal(q,[[2,1,0,0],[1,2,0,1],[0,0,1,0],[0,1,0,2]])
    train=np.zeros_like(q)
    train[0,3]=1
    near,far,mixed,n=x.classify(q,train)
    np.testing.assert_array_equal(n[0],[0,1,0,1])
    np.testing.assert_array_equal(mixed[0],[0,1,0,0])
    np.testing.assert_array_equal(far[0],[0,0,0,1])
    np.testing.assert_array_equal(near[0],[1,0,1,0])
    train[0,1]=1
    with pytest.raises(ArithmeticError):
        x.classify(q,train)
    with pytest.raises(ValueError):
        x.count_common([np.array([1,1])],3)
