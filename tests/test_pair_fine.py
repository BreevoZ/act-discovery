import numpy as np
import pytest
from actx import pair_fine as f


def group(x):
    return np.concatenate([x[...,:80].reshape(*x.shape[:-1],8,10).sum(axis=-1),x[...,-1:]],axis=-1)


def collect(x):
    return np.concatenate([x[...,:8],x[...,8:].sum(axis=-1,keepdims=True)],axis=-1)


@pytest.mark.parametrize('shape',[(147,146),(128,120),(160,172)])
def test_coarse_identity(shape):
    rng=np.random.default_rng(27)
    v=rng.normal(size=(5,*shape))
    mask=rng.random(shape)>.1
    h=13
    w=rng.normal(size=(3,shape[0]-2*h,shape[1]-2*h))
    w*=mask[h:-h,h:-h]
    ext=f.d.Extended(mask,np.ones_like(mask),v,h,h)
    u,s=f.contraction(w,ext,-3.)
    x,p=f.d.transform(w,ext,-3.)
    np.testing.assert_allclose(group(u),collect(x.sum(axis=-2)),atol=1.e-9)
    np.testing.assert_allclose(group(s),collect(p.sum(axis=-2)),atol=1.e-10)
    np.testing.assert_allclose(s[0].sum(axis=-1),np.einsum('iyx,jyx->ij',w,v[:,h:-h,h:-h]),atol=1.e-10)
