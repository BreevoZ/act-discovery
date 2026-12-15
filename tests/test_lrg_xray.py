import numpy as np

from actx import lrg_xray as a


def test_projection_matches_summed_cases():
    rng = np.random.default_rng(1406)
    v = rng.normal(size=(3,2,3,4,7,2,5))
    n = rng.uniform(5,60,size=(3,2))
    estimates = a.prior.all_cells(v,n)
    key = a.project(v,n)
    np.testing.assert_allclose(a.prior.primary(key),np.column_stack(
        [estimates[:,2,0,k,0,1,:2] for k in (0,4)]))


def test_empty_population_and_global_support_rule():
    rng = np.random.default_rng(5082)
    x = rng.normal(size=(15,10))
    x[:,[0,5]] = 10.
    x[2,:] = 0.
    x[1,:5] = 0.
    blocks = a.supported([x[:7],x[7:]])
    assert list(map(len,blocks)) == [6,8]
    meta, rows, cov = a.joint(blocks,(6,0),"example",reps=350)
    assert meta["usable"] and len(rows) == len(cov) == 4
    np.testing.assert_allclose([r["value"] for r in rows],a.prior.primary(x.sum(axis=0,keepdims=True))[0])
    x[1:,:5] = 0.
    meta, rows, cov = a.joint(a.supported([x[:7],x[7:]]),(6,0),"example",reps=350)
    assert not meta["usable"] and meta["missing"] > 10 and rows == cov == []
